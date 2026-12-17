# The exterior field and the finite work formula

Use the notation of [proof.md](proof.md). The field construction needs only a stationary simple process with finite local second count moments and finite (3).

## 1. Removing the low frequencies

Let $\nu$ be a smooth radial probability density supported between radii 1 and 2. Write $\nu_R(x)=R^{-3}\nu(x/R)$ and
$$
g_R=g-g*\nu_R,\qquad u_R=\eta*\eta*g_R,\qquad V_R=u_R*\xi.
$$
By Newton's theorem $g_R$ vanishes outside $2R$, equals $g-c/R$ inside $R$ for a fixed constant $c$, and is integrable. Its Fourier transform is
$$
\widehat g_R(k)=4\pi(1-\widehat\nu(Rk))/|k|^2
$$
with the continuous value at zero. It is nonnegative and bounded above off zero by $8\pi/|k|^2$. For $D_R=\frac12\mathbb E[f(0)(g_R*f)(0)]$, we have $D_R\to D$ by dominated convergence. This also applies to any other stationary state of finite $D$.

Define $F$ from $f$ by the translation spectral multiplier $4\pi i k/|k|^2$, zero at the origin. It is stationary with finite mean square by (3), has no invariant component, and $\operatorname{div} F=-4\pi f$ as distributions. In particular one can realize it by local $L^2$ limits of $\nabla g_R*f$ on probability space times bounded spatial sets. The identities follow first after testing with smooth compact kernels and then on a common countable dense family of tests. Set $P=\eta*F$. It is smooth almost surely with local supremum norms in $L^2$ by convolution. We have
$$
\nabla V_R=P-\nu_R*P . \tag{4}
$$
The multiplier identity holds first in mean square, then everywhere in space and for every real $R>0$ on a common full event by continuity and a countable dense set.

For any stationary locally square-integrable field $Y$ with finite mean square and no invariant component, and any smooth compact kernel $h$, $h_R*Y$ tends to zero locally uniformly almost surely and in mean square of the local supremum. Here are details for real dilations. For a fixed spatial origin use the pointwise ergodic theorem for translations on dilates of rectangular boxes. Boxes away from the origin can be expressed by signed differences of boxes anchored at the origin. Use rational endpoints, each anchored box in its appropriate orthant. The usual increasing-box theorem applies for integer dilations along each fixed shape, and the sandwich between consecutive integer dilations applied to positive and negative parts gives all real dilations. Approximate kernels by rectangular step functions on a fixed large cube. The error is bounded by the uniform approximation error times a bounded average of $|Y|$ on the same dilated cube. In mean square at the origin use the spectral theorem and dominated convergence. Translation of the evaluation point in a fixed compact set costs at most $C/R$ times the same type of average by differentiating the kernel. Its $L^2$ norm is uniformly bounded by Minkowski. These arguments also give a common almost-sure event for all such kernels. Apply this to $P$ in (4). Consequently $V_R(x)-V_R(x_*)$ converges locally uniformly in both senses, with limiting gradient $P$.

## 2. Returning to bare charges and a source cutoff

Set $W_R=g_R*\xi$. When the two kernel arguments stay inside radius $R$, the regularization constants cancel in $g_R-u_R=q$. In particular this identity holds for $|x|\le R-a$ where $a$ exceeds twice the support radius of $\eta$. Elsewhere
$$
g_R-u_R=q+e_R,\quad
\operatorname{supp}e_R\subset\{R-a\le |x|\le2R+a\},\qquad
\|\nabla e_R\|_\infty=O(R^{-4}).
$$
Indeed $e_R=\eta*\eta*(g*\nu_R)-(g*\nu_R)$. In the annulus, derivatives of order $j$ of $g*\nu_R$ are $O(R^{-1-j})$ by scaling and smoothness. Taylor expansion through first order cancels the first moment of $\eta*\eta$. In gradient differences this leaves third derivatives. The resulting contribution to anchored potentials is $O(R^{-4})$ times the count plus background mass in a ball of radius $O(R)$, hence tends to zero almost surely and in mean square. For the almost-sure bound one may enlarge cubes and apply the preceding ergodic theorem to unit-cube averages of $X$. Thus the anchored shell limit equals the anchored limit from $V_R$ plus the compact contribution $q*\xi$.

We verify explicitly that a cutoff centered in the **source** as in (1) has this same limit. On a fixed compact set of observation points the difference of the gradients of the two bare kernels is
$$
\nabla_x\{\chi(y/R)g(x-y)-g_R(x-y)\}
   = R^{-2} H(x/R,y/R).
$$
For $|x/R|$ small, $H(s,z)$ is smooth, supported in a fixed annulus of $z$, since the singularities cancel near the center and both gradients vanish sufficiently far out. For each component one may write $H(s,z)=H(0,z)+\sum_i s_i\partial_{s_i}H(0,z)+O(|s|^2)$ with uniform support. The remainder against $\xi$ is $O(R^{-4})$ times local mass on the large ball. For any of the smooth annular functions $J$ in the other terms we have
$$
R^{-2}\int J(y/R)\,\xi(dy)
= R^{-2}\int J(y/R) f(y)\,dy+o(1)
= \frac1{4\pi R^3}\int(\nabla J)(y/R)\cdot F(y)\,dy+o(1)\to0.
$$
The first error uses the vanishing first moment of $\eta$ and the same mass bound. The last limit is a weighted ergodic average with zero invariant component. The vanishing invariant component needs no ergodicity assumption on the law. All errors hold in both senses. Integrate the gradient comparison along the segment from $x_*$ to $x$. Removing the finitely many charges in $B$ gives (1), including the entire compensating background. This argument concerns the regular far part. Local Coulomb poles are retained as pair terms, with self pairs always excluded.

## 3. Work of one change

Let $\Delta Q_B$ be the expected change of the **total** unordered short pair sum touching $B$, with no assignment of half the crossing cost to the exterior. For the long part put
$$
a_R=\mathbb E\left[
\int(V_R(x)-V_R(x_*))\,\delta(dx)
+\tfrac12\iint u_R(x-y)\,\delta(dx)\delta(dy)\right]. \tag{5}
$$
It is the expected change for the smeared square including background. Its self term cancels by number conservation and the expression is independent of the coupling by expansion. The linear term converges since the anchored potentials converge in $L^2$ of the local supremum and $\|\delta\|_{\rm TV}\le2X(B)\in L^2$. In the second term $u_R=u-c/R$ on bounded sets for large $R$ and the constant drops out. Denote the finite limit by $a$.

To identify the result, use $q+u_R=g_R-e_R$ and expand the pair difference, including the background. The short background contributes $-\rho(\int q)\delta(B)=0$. For large $R$ the error $e_R$ does not touch interior pairs and its anchored exterior contribution vanishes by the gradient estimate and Cauchy–Schwarz. Interior $g_R$ constants cancel on both sets of unordered pairs, and the exterior limit including background is (1). Thus
$$
\Delta Q_B+a
=\mathbb E[\mathcal P_B(X')-\mathcal P_B(X)+\int U_B\,d\delta]. \tag{6}
$$
For rigor with the singular local terms, choose a fixed large collar and keep the finitely supported bare pair terms in it separate from all far terms. The incoming pair cost is integrable by finite $Q$ and second count moments, and the outgoing one is either integrable by the same comparison or positive infinite. Smooth bounded contributions on the collar are integrable by second moments. Equations (5)–(6) still specify the extended cost in the latter case. The final work does not depend on $\eta$, $\nu$, the anchor or the chosen smooth cutoff.
