# All local germs and their primitive Jacobian

We prove the implication from (3) to (4) of [the main argument](proof.md). The two ends of the punctured plane are both necessary. In particular no assumption of a finite angular measure is made.

## 1. Dimension bound at an arbitrary point

Fix $\rho=\rho_j$ and suppress the index $j$. For integers $k$ put $f_k=D_k B$. These solve
$$
 \partial_z f_k=\rho f_{k+1},\quad \partial_w f_k=\rho f_{k-1},\qquad
 kf_k+\rho z f_{k+1}-\rho w f_{k-1}
       -\rho\sum_d d g_d f_{k+d}=0 . \tag{5}
$$
The first two identities use the eigenvalue equation. The last follows by applying $D_k$ to (3), commuting through $J$ and using $D_kD_d=D_{k+d}$ on this eigenspace. At a fixed point, any $2r$ consecutive values determine all the rest by solving for one outer value at a time, since $g_{\pm r}\ne0$ and $r>1$. All mixed Taylor coefficients follow. This bounds the complex dimension of the space of germs by $2r$.

Consider
$$
 I_\gamma(z,w)=\int_\gamma e^{\rho(zt+w/t-G(t))}\,\frac{dt}{t} . \tag{6}
$$
Choose the $r$ unit rays $t=\eta x$, $x>0$, with $g_r\eta^r=|g_r|$ as exits at infinity. Choose the $r$ rays with $g_{-r}\eta^{-r}=|g_{-r}|$ as exits at zero. For each exit draw a path from 1 along the unit circle to its ray and then radially to its end. Write $I_e$ for the path integral. Each converges normally on compact parameter sets, also with arbitrary Laurent powers in the integrand. Differences $I_e-I_{e_0}$ for one fixed reference exit and all $e\ne e_0$, together with the integral on the unit circle, give $2r$ entire solutions. Indeed $D_k$ inserts $t^k$, and (3) is integration of a total derivative with cancelling endpoints. The circle solution is nonzero because its normalized pure jets at the origin are all Laurent coefficients, up to indexing and a common factor, of the nonvanishing function $e^{-\rho G}$.

## 2. Isolating an exit

Fix an infinity exit $\eta$ and hold $w$ fixed. Set
$$
 z=R/\eta,\qquad l=(R/(r|g_r|))^{1/(r-1)},\qquad
 \tau=\eta l,\quad \Lambda=Rl,\quad t=\tau u.
$$
On the positive ray in $u$ the phase divided by $\rho\Lambda$ is
$$
 \phi_l(u)=\phi(u)+o(1),\qquad \phi(u)=u-u^r/r .
$$
Convergence holds with all derivatives near 1. The maximum of the limiting real phase is strict at 1, with value $1-1/r$ and second derivative $1-r$. At a different infinity exit $\eta'$ the real limiting phase is $\Re(\eta'/\eta)u-u^r/r$ with strictly smaller maximum on $[0,\infty)$. These comparisons also hold as exponential upper bounds for the full integrals, including insertions $t^k$ for the fixed indices used below. On $u\ge1/l$ the negative powers and $w/t$ are bounded before division by $\Lambda$. The lower positive powers divided by $\Lambda$ are $O(l^{-1})(1+u^{r-1})$. Thus large $u$ has a uniform negative multiple of $u^r$ as an upper bound and bounded intervals away from 1 on the selected ray have a fixed gap. The compact connecting arcs, unit circle and zero ends cost at most $C_w e^{\rho R}$ since $|t|\le1$ there with integrable attenuation at zero. These estimates are locally uniform for bounded $w$.

For the selected ray let $u_l=1+o(1)$ be the unique nearby critical point of $\phi_l$. It exists by the simple zero of the limiting derivative. On a small fixed neighborhood replace the real segment by a parallel segment through $u_l$ with short end connectors. This is a deformation away from zero, and the connectors still have a strict gap by convergence there. On the shifted segment the real part falls from its central value by at least a constant times squared distance, by the second derivative test. Consequently the selected integral has a nonzero leading Gaussian term with magnitude
$$
 \exp\{\rho\Lambda(1-1/r+o(1))\}\Lambda^{-1/2}.
$$
Details of the moment version are given in Section 4. This is exponentially larger than every other path in this comparison. For a zero exit, exchange $z,w$ and replace $t$ by $1/t$ and $G(t)$ by $G(1/t)$. The orientation sign in the differential has no effect on the comparison.

A relation among the candidate solutions can be written as a sum of single-exit integrals with coefficients summing to zero, plus a multiple of the circle. Each nonzero infinity coefficient is impossible by the corresponding growth ray. The same argument at zero excludes every nonzero zero-exit coefficient. Then the circle coefficient vanishes. Entire functions independent in this way are independent as germs at every point by analytic continuation. Together with (5) this proves exhaustiveness and the asserted entire extension.

For a sum of modes, if any infinity coefficient occurs, take the largest $\rho$ having such a coefficient and pick one of its occupied infinity exits. All smaller $\rho$ have strictly smaller exponential rate there, and larger $\rho$ have only zero and circle terms. If only zero exits and circles occur with some nonzero exit coefficient, use the swapped coordinates instead. We have a unique dominant integral simultaneously for all the required Laurent insertions.

## 3. If only circles occur

A direct argument also treats this case. Put $a=|g_{-r}|$, choose $|\eta|=1$ with $-g_{-r}\eta^{-r}=a$, and take
$$
 z=R/\eta,\qquad l=(ra/R)^{1/(r+1)},\qquad
 \tau=\eta l,\quad\Lambda=Rl,\quad t=\tau u .
$$
Deform each circle to $|u|=1$. The scaled phase converges on a fixed annulus around this circle, with derivatives, to
$$
 \phi(u)=u+u^{-r}/r,
$$
because $1/(l\Lambda)\to0$ and the lower negative powers are $o(\Lambda)$ before scaling. Its real part has a unique maximum on the circle at 1, with value $1+1/r$. Also $\phi'(1)=0,\ \phi''(1)=1+r$. In the angle coordinate the second derivative is $-(1+r)$. Make the same short shift through the true saddle in the complex angle coordinate. The complement away from that saddle retains a fixed gap. Now the largest $\rho$ with nonzero circle coefficient uniquely dominates.

## 4. Centered second moment

Let $I$ be the dominant integral times its coefficient, $T=\rho\Lambda$ and $\langle a\rangle$ denote the normalized integral with an extra factor $a(u)$. The normalization uses a complex weight. No positivity of this weight is invoked. The relevant saddle $u_l$ tends to 1 in either regime. One has
$$
 \langle u-u_l\rangle=o(T^{-1/2}),\qquad
 \langle (u-u_l)^2\rangle=\frac{-1/\phi''(1)+o(1)}{T}.
$$
Indeed put $v=\sqrt T$ times the real displacement on the shifted contour in the segment or angle coordinate. The local exponent after subtracting the center tends to $\phi''(1)b^2 v^2/2$, where the limiting tangent $b$ is 1 on the ray and $i$ on the circle. The differential after rescaling has nonzero limiting factor $b$ since $u_l\to1$. Gaussian domination follows from the uniform quadratic drop, with the remaining pieces exponentially small. Hence the leading integral is a nonzero constant times $e^{T\phi_l(u_l)}/\sqrt T$ (here $\phi_l$ denotes the actual scaled phase in both cases). The first rescaled moment vanishes by oddness. The second moment has the factor $b^2$ times the Gaussian variance $-1/(b^2\phi''(1))$. Absolute third moments locally, divided by the modulus of the original integral, are $O(T^{-3/2})$. Fixed Laurent powers on the complement have exponentially small normalized integrals by the tail estimates.

Taylor expanding $u^{-2}$ at $u_l$ therefore yields
$$
 \langle u^{-2}\rangle\langle u\rangle-\langle u^{-1}\rangle
 =-\frac{2+o(1)}{T\phi''(1)}. \tag{7}
$$
In fact the left side is minus the covariance of $u^{-2}$ and $u$, and the slope of the former tends to $-2$. Retaining only the point values would give zero here.

Up to exponentially small errors in the scaled factors, the quantities $B,B_z,B_w,V,V_w$ equal respectively
$$
 I,\quad \rho\tau I\langle u\rangle,\quad
 \rho I\langle u^{-1}\rangle/\tau,\quad
 I\langle u^{-1}\rangle/(\rho\tau),\quad
 I\langle u^{-2}\rangle/\tau^2 .
$$
All normalized Laurent moments appearing here tend to one. Substitution in $\mathcal D/(VB_z)$ gives (7) times $\rho/\tau$ divided by $\langle u^{-1}\rangle\langle u\rangle$, up to exponentially small error. This is exactly (4). On the ray $|\tau|\Lambda=Rl^2$ grows as $R^{1+2/(r-1)}$, on the circle as $R^{1-2/(r+1)}$. Both powers are positive and $V$ grows faster than any power. This completes the proof.
