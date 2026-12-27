# A separating slab for a viscous vortex filament with a corner

Denis Titov · PC-3961

## 1. Result and meaning of the comparison

The question in [Danesi, Merino and Vega, end of the introduction](https://arxiv.org/abs/2610.13457) asks about extending the smooth-filament description to corners for Giga–Miyakawa solutions. We use the quantitative benchmark of [Fontelos and Vega, Theorem 1, (6)](https://arxiv.org/abs/2311.12246), also restated in [Fontelos, Ispizua and Vega, (1.7)](https://arxiv.org/abs/2607.21439). Write $h=\sqrt{\nu t}$. Normalize $\Gamma$ as the actual flux in the initial vector measure $\Gamma T\,ds$. The straight-line peak in these units is $|\Gamma|/(4\pi h^2)$ by direct heat convolution.

**Theorem.** The smooth-curve expansion fails at a genuine corner, even if one can choose the moving centerline freely. In its place there is a nonlinear, self-similar two-ray limit at the corner.

More precisely let the initial filament be a closed embedded piecewise smooth regular curve with finitely many pieces. Fix a vertex $o$ with outward unit rays $a,b$ at angle $\alpha\in(0,\pi)$. The orientation is incoming on $a$ and outgoing on $b$. Set
$$
 n=\frac{b-a}{|b-a|},\quad s=\sin(\alpha/2),\quad c=\cos(\alpha/2),\quad
 Q=\sqrt{s^2+2c^2/\pi}<1.
$$
For each such curve and vertex, take $0<|\Gamma|/\nu$ sufficiently small. For the small mild vorticity solution defined in Section 2 there are $d,\delta,r_0>0$ such that for all small $t>0$
$$
 \sup_{\substack{|x-o|<r_0\\|n\cdot(x-o)|\le d h}}
 \frac{4\pi h^2}{|\Gamma|}|\omega(x,t)|\le 1-\delta .\tag{1}
$$
In fact the limsup on the central plane is at most $Q+C|\Gamma|/\nu$, with a curve-dependent constant. Also
$$
 \frac{h^2}{\Gamma}\omega(o+h y,t)\ \longrightarrow\ W_{\Gamma/\nu}(y)
 \quad\text{locally uniformly in }y. \tag{2}
$$
The profile is specified by a convergent iteration in Section 3.

In a sufficiently small fixed neighborhood of the vertex, take a moving arc joining the two arms, in the following minimal sense. It crosses the plane inside $B(o,r_0/2)$ with arclength at least $\lambda h$ available on each side of the crossing for some fixed $\lambda>0$. A continuous local continuation of the two sides converging to the initial subarc has such a crossing, by opposite signs at two fixed nearby points. For pointwise comparison no smooth tube is needed. At the crossing, even the magnitude misses the Oseen center value by a fixed fraction.

For the spatial $L^2$ comparison assume an embedded regular normal tube of radius $\lambda h$ on the indicated stretch, possibly reducing $\lambda$. In these coordinates write $X(\sigma)$ for the arclength curve, $\tau=X'$, and $z$ for a normal displacement. For **every** correction $J$ odd under $z\mapsto-z$, the error of
$$
 \omega_{\rm app}(X(\sigma)+z,t)
     =\frac{\Gamma}{4\pi h^2}e^{-|z|^2/(4h^2)}\tau(\sigma)+J(\sigma,z,t)
 \tag{3}
$$
on that tube has $L^2$ norm at least $c_0|\Gamma|h^{-1/2}$ for some $c_0>0$ independent of $t$. This rules out the $O(|\Gamma|h|\log(h^2)|)$ remainder of the cited smooth result. Its explicit first corrections are odd in the normal plane. The conclusion also allows arbitrary further corrections of $o(|\Gamma|h^{-1/2})$ in local $L^2$. The proof needs neither the binormal equation nor any choice of its clock. A square, with $Q=\sqrt{1/2+1/\pi}$, already gives a closed example.

## 2. The uniform small-data estimate

We include a construction so the solution class and the uniformity under enlargement of the curve are explicit. For the critical Morrey setting see [Bedrossian, Germain and Harrop-Griffiths, introduction](https://arxiv.org/abs/1809.04109). Change time to $u=\nu t$, write $w=\omega/\Gamma$, $\beta=\Gamma/\nu$, and let $\mu=T\,ds$. Denote the Biot–Savart map by $K$, with kernel acting by $v\mapsto v\times x/(4\pi |x|^3)$. Put
$$
 m(g)=\sup_{x,r>0}r^{-1}|g|(B(x,r)),\qquad
 \|w\|_X=\sup_{u>0}\{m(w(u))+u\|w(u)\|_\infty\}.
$$
For densities use total variation of the associated measure. We have $m(\mu)<\infty$ by covering the curve by finitely many pieces on each of which projection on a fixed direction has derivative at least $1/2$ in arclength. The same bound holds for translations and dilations with arclength scaled accordingly. The two-ray measure below also has linear growth. All these measures are divergence free, by integration along the oriented curves.

Use the integral equation
$$
 w=G_u*\mu +\beta\,{\cal B}(w,w),\qquad
 {\cal B}(v,w)_i(u)=\sum_j\int_0^u \partial_j G_{u-r}*
  \big[(Kv)_i w_j-(Kv)_j w_i\big] (r)\,dr ,
 \tag{4}
$$
where $G$ is the three-dimensional heat kernel. The antisymmetry preserves zero divergence. The sign follows from stretching minus advection. We claim
$$
 \|G_\cdot*\mu\|_X\le C m(\mu),\qquad
 \|{\cal B}(v,w)\|_X\le C\|v\|_X\|w\|_X. \tag{5}
$$
Indeed convolution by an $L^1$ kernel multiplies $m$ by at most its $L^1$ norm. Summing Gaussian bounds over the ball of radius $\sqrt u$ and its dyadic annuli gives
$$
 \|G_u*g\|_\infty\le C u^{-1}m(g),\qquad
 \|\nabla G_u*g\|_\infty\le C u^{-3/2}m(g).
$$
Splitting Biot–Savart at $\sqrt r$, the inner integral is at most $C\sqrt r\|v(r)\|_\infty$, the outer at most $C m(v(r))/\sqrt r$ by dyadic shells. The tensor in (4) thus has $m$ and sup bounds $C r^{-1/2}$ and $C r^{-3/2}$ times the two norms. For $m({\cal B})$ integrate $(u-r)^{-1/2}r^{-1/2}$. For the sup bound integrate $(u-r)^{-3/2}r^{-1/2}$ up to $u/2$ and $(u-r)^{-1/2}r^{-3/2}$ thereafter. Both give $O(u^{-1})$.

Choose a common bound $L$ on all initial $m$ norms under consideration, including the rays. Equation (5) gives a strict contraction on the ball of radius $2CL$ for $|\beta|$ small enough, increasing the absolute $C$ if necessary. In particular
$$
 \|w-G_\cdot*\mu\|_X\le C_L|\beta|. \tag{6}
$$
The limit has the prescribed distributional trace, since one can move the derivative to a smooth compact test and integrate $O(r^{-1/2})$ near zero. The smoothed tests have uniformly rapidly decreasing tails for $0<u\le1$, so linear growth suffices. On positive compact time slabs the convolution formula gives continuous representatives by discarding a time tail of length $\epsilon$ at cost $O(\sqrt\epsilon)$, then using smooth kernels. Positive-time regularity can also be seen directly. On a slab separated from zero the translated gradient kernel has $L^1$ difference bounded by $C\min(q^{-1/2},|z|q^{-1})$ for spatial shift $z$ and heat time $q$. Integrating gives spatial Hölder bounds of every order below one on smaller slabs. Biot–Savart preserves these bounds by splitting into a smooth local cutoff of its integrable singularity and a far kernel with integrable derivative against linear-growth measures. Applying one additional heat derivative in (4) then costs $O(q^{-1+\theta/2})$ on a $\theta$-Hölder product, by subtracting the value at the center. The same translate estimate with an extra derivative gives Hölder control of the gained derivative for any smaller positive exponent. Iterating on nested slabs gives spatial smoothness and the equation gives the time derivative.

This is the small mild branch, unique in the contraction ball. The estimates below refer to this branch.

A useful uniqueness refinement avoids prescribing the Picard iteration as an extra hypothesis. In unnormalized variables $v=\beta w$, restrict to any interval $(0,U)$ and suppose a mild solution is bounded in space on compact positive time slabs and satisfies $\sup m(v(u))\le\eta$ for sufficiently small $\eta$. Then it is the same solution. To see this, restart at any $u_0>0$ and set $Z(l)=\sup_{0<r\le l}r\|v(u_0+r)\|_\infty$. The restarted formula and (5) give
$$
 Z(l)\le C\eta+C(\eta+Z(l))^2.
$$
The function starts at zero and is continuous for positive $l$ in the interval. Indeed the heat formula away from zero gives sup-norm continuity by the same short-tail estimate and $L^1$ continuity of the kernels on the rest. A first crossing argument yields $Z\le 2C\eta$ after increasing $C$ and taking $\eta$ sufficiently small. Let $u_0\downarrow0$ to obtain a small $X$ norm restricted to $(0,U)$. Subtracting (4) for the two solutions now gives equality by (5). Here the mild integral from zero uses the same initial trace and the restart identity follows by the heat semigroup law. Thus the conclusion holds throughout the perturbative Morrey class.

## 3. What replaces the smooth core

Let $\mu_h$ be $h^{-1}$ times the pushforward of $\mu$ by $x\mapsto(x-o)/h$. By scaling (4) its solution is $w_h(y,u)=h^2w(o+hy,h^2 u)$. The tangent measure is
$$
 \mu_\angle=\int_0^\infty (-a\,\delta_{ra}+b\,\delta_{rb})\,dr.
$$
Denote its solution by $w_\angle$. This measure is unchanged by the same dilation about zero. Thus uniqueness gives $w_\angle(y,u)=u^{-1}W_\beta(y/\sqrt u)$, with $W_\beta=w_\angle(\cdot,1)$. Picard iteration of (4) converges geometrically to it.

We give a rate in (2) for sides $C^2$ up to the corner. Use $p(y)=(1+|y|)^{-1/2}$ and define
$$
 N_r(g)=m(p g)+r\|p g\|_\infty,\qquad
 \|g\|_Y=\sup_{0<r\le 1} r^{1/8}N_r(g(r)).
$$
For $0<r\le1$, $p(y)/p(z)\le(1+|y-z|)^{1/2}$. Hence the heat estimates in Section 2 apply with weights on both sides and identical time powers, by absorbing this ratio into a wider Gaussian. Also
$$
 \|p K g\|_\infty\le C r^{-1/2} N_r(g).
$$
Indeed the annuli of radii $2^j\sqrt r$ beyond the inner ball now cost a summable factor $2^{-j}(1+2^{j+1}\sqrt r)^{1/2}$. Placing the weight on either input gives
$$
 \|{\cal B}(v,w)\|_Y\le C\|v\|_X\|w\|_Y,\qquad
 \|{\cal B}(v,w)\|_Y\le C\|v\|_Y\|w\|_X.
\tag{7}
$$
Here one uses the weighted velocity estimate only when weighting the first input. The time integrals in (5) acquire the extra factor $r^{-1/8}$ at the source time, which is integrable even against $r^{-1/2}$ at zero and is compensated by the output time weight.

For clarity, the heat comparison is
$$
 N_r\big(G_r*(\mu_h-\mu_\angle)\big)
 \le C h^{1/4}r^{-1/8},\qquad 0<r\le1. \tag{8}
$$
When $r\le h^2$ the unweighted bound suffices. Otherwise truncate both pairs of arms at scaled arclength $R=(\sqrt r/h)^{1/2}\ge1$. We have $hR\le\sqrt h$. The discarded measures lie outside a ball of radius $c_1R$ in scaled coordinates by local regularity and separation of the rest of the curve. Their weighted $m$ is $O(R^{-1/2})$. For either retained arm with outward direction $e$, write its scaled position as $P(l)=le+O(hl^2)$ with $P'(l)=e+O(hl)$ on $0\le l\le R$. Include the corresponding orientation sign. The difference of tangent factors gives weighted $m$ cost at most $C hR$. For the position difference interpolate between $le$ and $P(l)$ in the heat kernel. Each intermediate parameterized measure has uniformly bounded linear growth because its projection derivative on $e$ is at least $1/2$, and position length is comparable to $l$. The vector displacement factor after weighting has size at most $C h R^{3/2}$. The heat derivative costs $C/\sqrt r$ in $N_r$ per unit of weighted $m$. Thus the total is bounded by
$$
 C(R^{-1/2}+hR+h R^{3/2}/\sqrt r)\le C'R^{-1/2},
$$
as asserted. These estimates use total variation after heat convolution. Before convolution the nearby curves may be mutually singular.

Subtract (4) and apply (7)–(8), decreasing the smallness threshold on $|\beta|$ once to absorb the two bilinear terms. All differences have finite $Y$ norm since $p\le1$. At time one we have proved the explicit bound
$$
 \sup_y (1+|y|)^{-1/2}|w_h(y,1)-W_\beta(y)|\le C h^{1/4}. \tag{9}
$$
Only one-sided $C^1$ regularity is needed for qualitative convergence. Indeed fix a small time cutoff $\epsilon>0$ in (8), bound the $Y$ contribution below it by $C\epsilon^{1/8}$, then truncate to any large fixed $R$ above it. The same interpolation uses $o(1)$ position and tangent errors at fixed $R$, leaving $O(R^{-1/2})$. Sending $R$ to infinity and then $\epsilon$ to zero proves convergence. No assertion about a universal rate for merely $C^1$ sides is needed.

## 4. Strict deficit on a separating slab

Put $L_\angle=4\pi G_1*\mu_\angle$. On $n\cdot y=0$ the two half-line weights agree because $a\cdot y=b\cdot y=m_0$ with $|m_0|\le c|y|$. Direct integration gives
$$
 |L_\angle(y)|=
 s\,e^{-(|y|^2-m_0^2)/4}(1+\operatorname{erf}(m_0/2)).
$$
For $z=s|y|/2$, bounding the error function by its tangent for positive argument and by zero for negative argument gives
$$
 |L_\angle(y)|\le(s+2cz/\sqrt\pi)e^{-z^2}
 \le \sqrt{s^2+2c^2/\pi}\sqrt{1+2z^2}\,e^{-z^2}\le Q.
\tag{10}
$$
Here the second inequality is Cauchy–Schwarz. The strict gap disappears at $\alpha=\pi$, as required for a straight filament.

This bound holds up to $o(1)$ for $L_h=4\pi G_1*\mu_h$ on the portion of the plane $|hy|\le r_0$, if $r_0$ is sufficiently small. On compact sets this follows from (8) or its qualitative version. To handle escape along the plane, on both original arms at arclength $l$ from $o$ the absolute normal coordinate is at least $sl/2$ for small $l$. Thus a point of the plane at distance $r$ from $o$ has distance at least $\min(r/2,sr/4)$ from these arms, splitting at $l=r/2$. All other portions remain at positive distance for small $r_0$. Hence on the scaled plane portion, any center with $|y|\to\infty$ escapes the support of $\mu_h$ by a distance tending to infinity. The Gaussian tail estimate with common linear growth gives $L_h(y)\to0$ there. This argument is necessary since (9) alone is local in the limit.

Uniformly $\|\nabla L_h\|_\infty\le C_L$. Projecting to the plane increases the comparison error by at most $C_L d$ when $|n\cdot y|\le d$. Together with (6), the bound on the slab is
$$
 Q+o(1)+C_L d+4\pi C_L|\beta|.
$$
Choose $\beta$ small, then $d$ small and then $h$ small compared with the strict gap in (10). This proves (1). No uniformity in the approach to a straight angle is asserted.

## 5. A lower bound in the norm of the smooth expansion

Take arclength zero at the crossing and choose a fixed $\epsilon>0$ so that $2\epsilon<\min(d,\lambda)$ and $e^{-\epsilon^2/4}\ge 1-\delta/2$. The sub-tube
$$
 |\sigma|<\epsilon h,\qquad |z|<\epsilon h
$$
lies in the slab and ball of (1) for small $t$. With an orthonormal normal frame the volume Jacobian in these coordinates is $1-X''(\sigma)\cdot z$. Regularity on radius $\lambda h$ implies $|X''|\le 1/(\lambda h)$, so the Jacobian is at least $1/2$ on the sub-tube. This uses no bound on torsion.

Let $e(z)$ be the error at fixed $\sigma$. The mean of the two approximants at $z,-z$ has norm at least $(1-\delta/2)|\Gamma|/(4\pi h^2)$ by oddness. The mean of the actual values has norm at most $(1-\delta)|\Gamma|/(4\pi h^2)$. Therefore
$$
 \frac{|e(z)|^2+|e(-z)|^2}{2}
 \ge\left|\frac{e(z)+e(-z)}{2}\right|^2
 \ge\left(\frac{\delta|\Gamma|}{8\pi h^2}\right)^2 .
$$
Integration with the Jacobian lower bound yields the claimed estimate, for instance $c_0=\delta\epsilon^{3/2}/(8\sqrt\pi)$. The same proof works whenever the normal-circle average of the corrections is zero, by angular averaging. In particular the first cosine and sine harmonics in the source cannot restore the peak.

This gives a negative answer for the smooth expansion at a corner and a controlled alternative (2), (9). The local error threshold here is smaller than the global leading $L^2$ size of order $|\Gamma|/h$. A much weaker global relative approximation that ignores the corner is compatible with the obstruction. No statement about large circulation, general weak-solution uniqueness, purely geometric tracking without a prescribed core, or a different order-one inner profile along some chosen path is made.
