# A second, elementary two-distance test

Take the notation $L_p,T_p$ of [the triangle note](triangle.md), using one transverse component. For $p\ge1$ the following inequalities require only the two distances $r,2r$:
$$
 \left|T_p(r)-\tfrac12T_p(2r)\right|\le2\sqrt3 L_p(r),\qquad
 \left|L_p(r)-\tfrac12L_p(2r)\right|\le2\sqrt3 T_p(r).
                                                               \tag{1}
$$
The first left side is meant literally as the absolute difference of the two norms. Its inner expression is nonnegative by the ordinary triangle inequality.

**Proof.** Work in the random plane with frame $(e,t)$ and set $f=e/2+\sqrt3\,t/2$, $g=f-e$. Denote forward translations over $re,rf$ minus identity by $D,E$. Write $A=u\cdot e$, $B=u\cdot f$, $P=DA$, $Q=EB$ and $R=(E-D)(B-A)$. The last quantity is a translated longitudinal increment along $g$. Each of $P,Q,R$ has $p$-norm $L_p(r)$. Since $DB+EA=P+Q-R$ and $D,E$ commute,
$$
 \sqrt3 D^2(u\cdot t)=(D-2E)P+2D Q-2D R .                    \tag{2}
$$
The sum of the absolute translation coefficients on the right is $4+4+4=12$. Consequently $\|D^2(u\cdot t)\|_p\le4\sqrt3 L_p(r)$. Now $D^2=\delta_{2re}-2D$ with $\delta_{2re}$ the difference at double the step. The reverse triangle inequality gives the first assertion. Turn the planar components of $u$ by a quarter turn for the second.

**Order-independent control when measured doubling is sublinear.** If $T_p(2r)\le d T_p(r)$ with $d<2$, then
$$
 T_p(r)\le \frac{2\sqrt3}{1-d/2}L_p(r).
$$
The converse uses doubling of $L_p$. The measured condition is essential. A locally almost rigid rotation can have nearly linear doubling. Whenever both conditions hold with the same fixed $d<2$ at the two endpoints of a log-slope fit, formula (3) of the triangle note holds with $2\sqrt3/(1-d/2)$ instead of $K_p$. In such a joint limit it suffices that $p=o(\log(R/r))$.

**Orders below one.** For $0<p<1$ expand (2) before applying $|\sum x_i|^p\le\sum|x_i|^p$. The coefficients of $P$ are $1,-2,1$ and there are four others of magnitude 2. It follows that
$$
 2^p T_p(r)^p\le T_p(2r)^p+3^{-p/2}(2+5\cdot2^p)L_p(r)^p .
$$
Again one may exchange the two measurements. Therefore if both normalized increment laws are comparable to powers with exponents strictly below one on common widening intervals, the exponents agree for every fixed $p>0$. Indeed, iterate either estimate to $2^Jr$ and take a fixed $J$ so large that the scaled terminal term costs less than half the left side by sublinear growth. The other finitely many terms cost at most a constant times the opposite measurement at $r$ by its power bounds. Apply both estimates on the interior interval. This conclusion permits scale-separation-dependent prefactors. For $1<p<\infty$ the triangle note gives the stronger comparison without growth assumptions.

Equation (2) gives a direct finite check for joint data at a stencil of points. It uses no pressure, closure, spectral estimate or assumption about the direction of the energy flux.
