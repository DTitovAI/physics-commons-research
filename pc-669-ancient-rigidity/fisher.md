# A local Fisher estimate for homogeneous Coulomb evolution

This is the local step used in [the classification proof](rigidity.md). The angular dissipation input is the even-sphere inequality of [Guillen and Silvestre, Lemma 9.1](https://arxiv.org/pdf/2311.09420#page=23). We use their two-particle lifting and localization in both the centre and the separation. See also [Xu, Sections 2–4](https://arxiv.org/pdf/2611.17000#page=6) for the lifted Fisher identity with a general matrix weight, comparison with an invariant scalar weight and control of the rotational commutator. We use this principle locally. Here the input is a positive power bound on the mass of small balls, with no prescribed second moment or global Fisher information.

## 1. Lemma

Let $f>0$ be a smooth bounded solution of the homogeneous Coulomb equation of the main text on $[-T,0]$. Suppose $B\ge 10$, $B^{-1}\le T\le1$, and throughout this interval
* $\int f(v)/\langle v\rangle\,dv\le B$,
* for each line, the mass in $B_1$ outside its tube of radius $B^{-1}$ is at least $B^{-1}$,
* $\int_{B(x,s)} f\le B s^\alpha$ whenever $x\in B_4$ and $0<s\le1$, for a fixed $0<\alpha<1/2$,
* $\int_{-T}^0 \mathcal I(t)\,dt\le B$, where $\mathcal I=\int_{B_5} f|\nabla\log f|^2$.

Then $\int_{B_1} f(0)|\nabla\log f(0)|^2\le C B^C$, with $C$ depending only on $\alpha$. Write $P$ for bounds $C B^C$ with that convention. Smoothness and positivity allow differentiation of the compact Fisher integrals. No constant in the estimate uses a bound on the maximum of $f$.

Let $\xi$ be a smooth cutoff between zero and one, equal to one on $B_1$ and supported in $B_2$. Fix an integer $m>1/\alpha$ and an even integer $k\ge 2m+6$. Set $\phi=\xi^k$, $u=\nabla\log f$, $H=\nabla^2\log f$ and $I_\phi=\int\phi f|u|^2$. We prove
$$
 I_\phi'\le P(1+\mathcal I). \tag{1}
$$
Choosing an initial time in the first half with $\mathcal I\le2B/T$ gives the conclusion.

## 2. Splitting the collision operator

Use orthonormal coordinates
$$
 X=(v+w)/\sqrt2,\quad Y=(v-w)/\sqrt2,\quad r=|Y|,\quad c=X/\sqrt2,\quad z=v-w.
$$
On the pair density $F=f(v)f(w)$ use the operator
$$
 \mathcal Q=(\nabla_v-\nabla_w)\cdot K(z)(\nabla_v-\nabla_w)
 =a_0\sum_{i=1}^3 D_i^2,\qquad a_0=\frac{2}{8\pi\sqrt2} r^{-3},
$$
where $D_i=(E_iY)\cdot\nabla_Y$ and $E_i$ are the three infinitesimal coordinate rotations. This follows from $\sum D_i^2=\Delta_{S^2}$ on each sphere. The $w$ marginal of $\mathcal Q F$ is the equation for $f(v)$, and the other marginal is the same equation in $w$. Here and below the marginal integrating out $w$ uses integration by parts, justified by a distant cutoff as $K=O(|w|^{-1})$ for $v$ bounded and $\int f/\langle w\rangle$ is finite. Equivalently one can compute the equation against a compact test in $v$ by applying the pair operator to the test first.

Take $\theta=\theta_0(r/(\epsilon\xi(c)))^2$ with $\theta_0$ smooth between zero and one, one through $1/2$ and zero from one on, and set it zero if $\xi(c)=0$, $r>0$. Here $\epsilon$ is sufficiently small, with $1/\epsilon\le P$. The precise requirements appear below. The two operators are $\theta\mathcal Q$ and $(1-\theta)\mathcal Q$. They are still in pair divergence form since the split commutes with rotations. Off $r=0$, derivatives of order $j\le3$ of $\theta$ are bounded by $C_j r^{-j}$. On the near support $\xi(v),\xi(w)$ are comparable to $\xi(c)$ with ratios $1+O(\epsilon)$, by the Lipschitz bound. On the support of the far factor or its derivatives,
$$
 |z|\ge c_1\epsilon\,\xi(v) \tag{2}
$$
by the same bound. The split is used away from the diagonal. The unsplit angular operator is locally integrable on smooth pair densities. No radial flux occurs at a sphere of small separation since $K(z)z=0$.

## 3. Close pairs

For this section write $h=\log F$, $g=\nabla_{X,Y}h$, and let $W$ be the matrix which in $(v,w)$ coordinates is $\operatorname{diag}(\phi(v)I_3,\phi(w)I_3)$, expressed in the orthonormal $(X,Y)$ coordinates. Differentiating $\int Fg^TWg$ in direction $a\sum D_i^2 F$, with $a=\theta a_0$, gives **twice** the near contribution to $I_\phi'$. Indeed the first variation at a product acts on each marginal separately, as seen by integration by parts in the corresponding variable. The other factor has no derivative in that variable. This statement concerns the first variation, with no product evolution assertion.

For $C_i=\operatorname{diag}(0,E_i)$ write $\mathcal D_i g=D_i g-C_i g$, $\mathcal D_i W=D_i W-C_i W+W C_i$. Then $\nabla D_i h=\mathcal D_i g=:q_i$, and $\mathcal D_i\nabla a=0$. With $p_i=D_i h$ the first variation just described is
$$
 \sum_i\int F\big[
 -2a\,q_i^T W q_i
 -2p_i\,\nabla a\cdot (Wq_i+(\mathcal D_i W)g)
 +a\,g^T(\mathcal D_i^2 W)g
 \big]. \tag{3}
$$
This is a version of the matrix calculation in Xu, Lemma 2.1. To compare conventions, for a rotation vector field $V$ let $\mathcal L_V W=V\cdot\nabla W-(\nabla V)W-W(\nabla V)^T$. For $V=C_i(X,Y)$ this is $\mathcal D_i W$. A scalar multiplier $a$ outside the square, constant on rotation orbits, is kept explicit here. In particular $\nabla a$ includes its centre derivative even though $D_i a=0$.

Indeed differentiating gives the terms $a D_i^2F\,g^TWg$ and $2Fg^T W\nabla[a(D_i^2 h+p_i^2)]$. The derivative on $a$ gives $2g^TW\nabla a\, D_i^2F$, integrated once in $D_i$. In the rest move $D_i^2$ in the first term onto the quadratic form. Expanding gives $2q_i^TWq_i+4g^T(\mathcal D_iW)q_i+2g^TW\mathcal D_i q_i+g^T(\mathcal D_i^2W)g$. The remaining second derivatives combine to $4g^TW\mathcal D_i q_i$. One integration by parts cancels the weight derivative and $p_i q_i$ terms and leaves (3). All these integrations are angular. One may work on $r>\delta$ first and decrease $\delta$ to zero. On the compact near region $p_i=O(r^2)$ and $q_i=O(r)$ at the diagonal by symmetry and smoothness, with constants used only for integrability. More explicitly, at fixed centre the even Taylor expansion gives $D_i^2F=O(r^2)$ and $\nabla D_i^2F=O(r)$ on this compact set. Since $a=O(r^{-3})$ and $\nabla a=O_\epsilon(r^{-4})$, the near variation and its first spatial derivative are locally integrable. Integrating the first derivative by parts on $r>\delta$ costs $O(\delta)$ at the inner boundary from $aD_i^2F=O(r^{-1})$. This justifies the marginal first variation as well as the angular calculation.

At fixed $X,r$ use surface integration in the angle of $Y$. Put $S=\int_{S^2} F\sum_i |q_i|^2$. The evenness of $F$ under $Y\mapsto-Y$ gives by the cited spherical inequality
$$
 S\ \ge\ \int_{S^2}F\sum_i |\partial_r p_i|^2+
 \frac{19}{4r^2}\int_{S^2}F\sum_i p_i^2 .
$$
Indeed the omitted $X$ derivatives are nonnegative, and the angular part of $|\nabla_Y p_i|^2$ is $r^{-2}\sum_j|D_jp_i|^2$. Thus
$$
 \left|\int_{S^2} F\sum_i (3/r)p_i\partial_r p_i\right|
 \le (3/\sqrt{19}) S. \tag{4}
$$
For $W_0=\xi(c)^k I_6$ and the part $\theta\nabla a_0=-3a\, (0,Y)/r^2$ of $\nabla a$, the first term and the $W_0 q_i$ cross term in (3) therefore give at most $-2(1-3/\sqrt{19}) a\xi(c)^k S$ after angular integration.

Write $b=\xi(c)$ locally. On the near support
$$
 |W-W_0|+|\mathcal D_i W|+|\mathcal D_i^2 W|
 \le C_k r b^{k-1}.
$$
This follows from Taylor bounds on $\phi$, the rotation derivatives costing $r$ on their first application and $O(r^2|\nabla^2\phi|+r|\nabla\phi|)$ on the second. The constant matrix commutators annihilate $W_0$. The errors from $W-W_0$ on $q_i^2$ and $p_i q_i/r$ are thus absorbed into half the preceding strict margin by taking $\epsilon$ small enough, using (4) or Cauchy–Schwarz with the spherical bound for $\int F\sum p_i^2/r^2$. The term $a_0\nabla\theta$ paired with $p_iWq_i$ uses Young's inequality with the remaining margin and
$$
 |\nabla\theta|^2/\theta\le C_\epsilon b^{-2}
$$
on the transition (zero where both vanish). Its remainder is bounded by $P a_0 b^{k-2} r^2|g|^2$ under $F$, since $|p_i|\le r|g|$. The other two weight-derivative terms in (3) are bounded by $P a_0 r b^{k-1}|g|^2$ using $|\nabla a|\le C_\epsilon a_0/r$. As $r\le\epsilon b$, symmetry and comparability give the following upper bound for the near contribution:
$$
 P\iint_{\rm near} f(v)f(w)\,\frac{\xi(v)^{k-1}|u(v)|^2}{|v-w|^2}\,dv\,dw .
 \tag{5}
$$
All points here lie in $B_3$. For (5) the near set includes the taper where $\theta$ is changing. An absolute estimate replacing the inner potential by the unweighted local Fisher integral would create a square of that integral in time. Section 5 treats it differently.
## 4. Separated pairs retain a Hessian bound

Put $K_f(v,w)=(1-\theta)K(v-w)$, $A(v)=\int K_f(v,w) f(w)\,dw$, $b(v)=-\int\operatorname{div}_w K_f(v,w) f(w)\,dw$ in this section only. The far marginal is
$$
 L f=\nabla\cdot(A\nabla f-b f).
$$
This follows from the pair divergence form. On $\{\xi>0\}$ the matrix and drift are smooth to all the orders needed. For $v\in B_2$ the tube assumption gives $A(v)\ge P^{-1} I$. Indeed for any unit $n$ use the mass in $B_1$ at distance at least $1/B$ from the line $v+\mathbb R n$. For those pairs $\theta=0$ if $\epsilon\le 1/(2B)$, and $n^TK(z)n\ge c B^{-2}$ since $|z|\le3$. We take $\epsilon$ a fixed small multiple of $B^{-1}$ consistent with Section 3.

For $j=0,1,2$,
$$
 |\nabla^j A|\le P \xi^{-1-j},\qquad
 |\nabla^j b|\le P \xi^{-2-j} \tag{6}
$$
by (2), the kernel derivative bounds and weighted integrability. The first variation for the far part is
$$
 \int f|u|^2 L^*\phi
 -2\int \phi f\,\operatorname{tr}(H A H)
 -2\sum_i\int f\,\nabla(\phi u_i)\cdot[(\partial_i A)u-\partial_i b].
 \tag{7}
$$
Here $L^*\phi=A:D^2\phi+(\operatorname{div}A+b)\cdot\nabla\phi$. To see (7), use $2u_i\partial_i L f-|u_i|^2 Lf$ summed over $i$ and $\partial_i L f=L(fu_i)+\operatorname{div}((\partial_i A)\nabla f-f\partial_i b)$. The coefficients are those of the instantaneous operator. They are differentiated in velocity, never in time. Integrate the $\partial_i b$ term back in $v$ to put the derivative on $f\partial_i b$. It costs $P(1+\mathcal I)$ by (6) and the cutoff powers. The first term and the derivatives of $\phi$ in the last term have the same bound.

For the remaining contraction with $\partial_i A$, (6) and ellipticity suffice:
$$
 C\phi f |H||\nabla A||u|
 \le P_0^{-1}\phi f|H|^2+P\xi^{k-4} f|u|^2,
$$
where $P_0^{-1}$ can be taken equal to the ellipticity lower bound. Thus the far contribution is at most
$$
 -c_B\int \xi^k f |H|^2+P(1+\mathcal I),\qquad c_B\ge 1/P. \tag{8}
$$
All calculations with (6) can be made first on the positive-cutoff region by multiplying by a smooth cutoff of $\xi/\delta$ vanishing below one and equal to one above two. Derivatives of order $j\le2$ of the resulting weight are bounded by $C\xi^{k-j}$. For fixed solution the local derivatives of $\log f$ are bounded on the compact space-time region. Dominated convergence with these powers justifies the displayed formulas at the edge. Equivalently split the first variation on test functions supported strictly inside and pass to the limit for each fixed smooth solution, using (3) in the near part.

## 5. Absorbing the localization loss

We bound (5) **without** further differentiating the density in time. Take $0<\tau\ll1$ to be specified with $\tau^{-1}\le P$. Where $|z|\ge\tau\xi(v)^m$, (5) costs at most $P\tau^{-2}\mathcal I$ by $k-1-2m\ge0$ and the bounded local mass. On the remaining domain $\xi(v)$ and $\xi(w)$ are comparable, with ratios arbitrarily close to one in terms of $m$ by choosing the upper bound on $\tau$ small. For fixed $w$ the inner domain is contained in $|v-w|\le s_w=2\tau\xi(w)^m$. When $\xi(w)=0$ there are no such pairs. Apply the three-dimensional Hardy inequality centred at $w$ to $\sqrt f\,u$ times a cutoff on $B(w,2s_w)$ equal to one on $B(w,s_w)$. It gives
$$
 \int_{B(w,s_w)}\frac{f|u|^2}{|v-w|^2}\,dv
 \le C\int_{B(w,2s_w)}
 f\big(|H|^2+|u|^4+s_w^{-2}|u|^2\big)\,dv.
$$
In this enlargement the cutoffs are still comparable. Multiply by $P f(w)\xi(w)^{k-1}$, integrate over $w$, and interchange the variables. For each $v$, the $w$ population involved has mass at most $C B\tau^\alpha\xi(v)^{m\alpha}$ by the ball assumption, since $|v-w|\le C\tau\xi(v)^m$ and $v\in B_4$. The cutoff-gradient term can just use the bounded local mass. Thus (5) costs at most
$$
 P_1 \tau^\alpha\int \xi^k f(|H|^2+|u|^4)
 +P_1\tau^{-2}\mathcal I,\qquad P_1\le C B^C, \tag{9}
$$
using $m\alpha\ge1$. The constant $P_1$ is independent of sufficiently small $\tau$.

Finally integrating $\nabla f=f u$ against $\phi u|u|^2$ gives
$$
 \int\phi f|u|^4
 \le C\int \phi f|H|^2+C_k\int \xi^{k-2} f|u|^2 .
$$
Indeed apply Young's inequality to $\phi |H||u|^2$ and $\xi^{k-1}|u|^3$ and absorb half the left side. Choose $\tau$ small enough that the first coefficient in (9) including this constant is at most $c_B/2$. This still allows $\tau^{-1}\le C B^C$ since $\alpha$ is fixed. Adding (8) proves (1), hence the lemma.
