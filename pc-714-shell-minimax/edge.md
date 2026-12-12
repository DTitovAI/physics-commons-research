# Exact minimax rule with a fourth moment

This document proves the uniform residual bound (6) in [the main proof](proof.md). The [complex extension and approximation polynomial](certificate.md) are used only for the interior step. All constants below are dimensionless. The routines `edge, patch_net, halve, split, rects` in [verify.py](verify.py) check the stated elementary inequalities using rational arithmetic.

## 1. An independently solvable boundary

Use squared amplitudes $(a,3-a,0)$, $0\le a\le3$. Translate phases so the first component is the heat-evolving shear $\sqrt a\,e^{-\nu t}\cos s_3$. The second component is transported by this shear, is independent of $s_2$, and has the form
$$
 \sqrt{3-a}\ e^{-\nu t}\operatorname{Re}(e^{i s_1}f(t,s_3)),\quad
 f(0,\cdot)=1,\quad
 \partial_t f=\nu\partial_{33}f-i\sqrt a\,e^{-\nu t}\cos s_3\,f .
$$
The other component vanishes and pressure may be constant. This follows by direct substitution. The first shell of the transported component uses only the mean $h$ of $f$ in $s_3$. For the layered reduction compare [Schöpke, issue 84](https://github.com/OpenRSI-Foundation/physics-commons/issues/84) and [issue 638](https://github.com/OpenRSI-Foundation/physics-commons/issues/638).

The heat iteration expands $h=\sum_{m\ge0}(-a)^m H_m(t)$ with $H_0=1$. The $2m$ multiplications by cosine give walks of $2m$ nearest-neighbor unit steps from zero back to zero in the third frequency. Each walk has weight $2^{-2m}$ integrated over the ordered time simplex, multiplied by the heat and shear damping factors. Odd walks cannot return. The undamped coefficient is
$$
 H_m^0(t)=\binom{2m}{m}\frac{t^{2m}}{2^{2m}(2m)!}
          =\frac{(t^2/4)^m}{(m!)^2}.
$$
Since each visited frequency has absolute value at most $m$ and every interaction time is at most $t$,
$$
 e^{-\nu t(m^2+2m)}H_m^0(t)\le H_m(t)\le H_m^0(t).
$$
These bounds give absolute convergence on every compact amplitude set, also after any fixed number of amplitude derivatives.

The first-shell energy of the transported component is $(3-a)e^{-2\nu t}h(t)^2/4$. Let $J_m=\sum_{l=0}^m H_l H_{m-l}$. In (2) the uncoupled shear and the constant term of $h^2$ cancel. Therefore
$$
 \begin{aligned}
 G(a)&=F_T(a,3-a,0)
   =\sum_{m\ge1}(-1)^{m+1}g_m (3-a)a^m,\\
 g_m&=\tfrac14\left(e^{-2\nu T}J_m(T)+2\nu\int_0^T e^{-2\nu t}J_m(t)\,dt\right),\\
 c_m^{\rm E}&=\frac{\binom{2m}{m}}{4\cdot 64^m(m!)^2},\\
 0&\le c_m^{\rm E}-g_m\le \mu(m^2+2m+2)c_m^{\rm E},\qquad \mu=10^{-6}/4 .
 \end{aligned}                                                         \tag{7}
$$
For the upper bound on $g_m$, the weights in parentheses have total mass one and $J_m(t)\le J_m^0(T)$. The convolution of the undamped coefficients gives $J_m^0(T)/4=c_m^{\rm E}$. For the lower bound keep just the terminal term, use $l^2+(m-l)^2\le m^2$ and $e^{-x}\ge1-x$. These are bounds for common coefficients, so cancellation when evaluating linear combinations of $G$ and $G'$ at several points may be performed **before** applying the absolute coefficient errors.

## 2. Two extremal points on the edge

Write $b=3-a$, $\Delta(a)=[G(a)-G(b)]/2$. We detail how the exact arithmetic in `edge` isolates its critical point.

For $m\ge10$ each term and its first three derivatives on $[0,3]$ are bounded by
$$
 M_m=c_m^{\rm E}3^{m+1}(m+1)^3 .
$$
For example differentiate $3a^m-a^{m+1}$ and bound its two parts for each positive derivative. For zero derivatives use $(3-a)a^m\le 3^{m+1}$. The ratio $M_{m+1}/M_m<1/2$ follows directly from (7). Thus the omitted tail costs less than $2M_{10}<10^{-17}$. For $m=1,\ldots,9$ evaluate with (7). In the third derivative the $m=1$ term vanishes, the $m=2$ term gives $6g_2$, and subsequent terms are bounded in absolute value by
$$
 c_m^{\rm E}3^{m-2}[m(m-1)(m-2)+(m+1)m(m-1)].
$$
The verification gives $0.0005<G'''<0.0006$ and $|G'|,|G''|<0.1$.

Consequently $G''$ is strictly increasing and $\Delta''(a)=(G''(a)-G''(b))/2<0$ for $a<3/2$. With $a_0=0.633966$, $w=10^{-8}$, the code checks $\Delta'(a_0-w)>0$ and $\Delta'(a_0+w)<0$ from $\Delta'(a)=[G'(a)+G'(b)]/2$. Its unique root $a_*$ maximizes $\Delta$ on this half edge. The function $\Delta$ vanishes at both ends of the half edge, so the maximum is positive.

For $|a-a_0|\le w$ put
$$
 c(a)=\frac{G'(a)-G'(b)}{2(b-a)},\qquad d(a)=\frac{G(a)+G(b)}{2}-c(a)ab .
$$
Here $b-a>1.7$. The first two derivative bounds give $|c'|<1/4$, and $d'=-ab\,c'$ gives $|d'|\le3/4$. In evaluating $\Delta(a_*)$ from $\Delta(a_0)$ the error from the root interval is at most $w^2/20$ by stationarity and $|\Delta''|<1/10$. The errors of the linear functionals at $a_0$ use (7) and at most four times the series-tail bound each. With $c_\nu=c(a_*)$, $d_\nu=d(a_*)$ and the fixed coefficients from the main proof, the certified bounds are
$$
 \begin{aligned}
 |c_\nu-c_0|&<2\cdot10^{-8},\qquad |d_\nu-d_0|<10^{-8},\\
 0.00011688296&<\Delta(a_*)<0.00011688359.
 \end{aligned}                                                          \tag{8}
$$

Now let $R(a)=G(a)-c_\nu a(3-a)-d_\nu$. The two derivative zeros at $a_*$ and $b_*=3-a_*$ follow from the definition of $c_\nu$ and $\Delta'(a_*)=0$. Its derivative is strictly convex because $G'''>0$. Hence $R'$ is negative between those zeros and positive outside. The endpoint values are equal, $R(0)=R(3)=-d_\nu$. Thus the global maximum and minimum on this edge are $R(a_*)=\Delta(a_*)$ and $R(b_*)=-\Delta(a_*)$. By cyclic symmetry this controls every edge.

## 3. Excluding larger interior errors

Use cyclic orientation to make $z$ the smallest coordinate. Write $x=3u$, $y=3-3u-z$. The resulting domain is
$$
 0\le u,z\le1,\qquad z\le3u,\qquad 3u+2z\le3 .
$$
Define the exact residual $\mathcal R=F_T-c_\nu p-d_\nu$ and the rational polynomial $Q=H_T-c_0 p-d_0$ in these two parameters. From (8), the real error in the series certificate and $p\le3$,
$$
 |\mathcal R-Q|<7.5\cdot10^{-7}+3(2\cdot10^{-8})+10^{-8}.
$$
For the derivative at fixed $u$ the complex disk of radius $1/4$ in $z$ changes $y$ by the opposite amount and therefore stays in the amplitude-squared domain of radius $7/2$. The complex error estimate and Cauchy's first derivative inequality give
$$
 |\partial_z(\mathcal R-Q)|<4(2.5\cdot10^{-6})+3(2\cdot10^{-8})<11\cdot10^{-6}.
$$
Here $\partial_z p=y-z$ at fixed $x$.

The following finite procedure uses exact bivariate Bernstein bounds. The degree of $Q$ is at most six in each variable. Write the polynomial on a unit square with basis $\binom6i u^i(1-u)^{6-i}\binom6j z^j(1-z)^{6-j}$. Its range is enclosed by the smallest and largest coefficients since these basis functions are nonnegative and sum to one. The monomial $u^r z^s$ contributes coefficient $\binom ir\binom js/(\binom6r\binom6s)$, zero if either upper index is too small. This follows from the binomial theorem after taking out $u^r z^s$.

The routine `patch_net` expands the polynomial by the binomial formula and forms this array. For each coordinate, `halve` transforms a row to its two half-interval rows by successive adjacent averaging. Indeed, on the first half substituting $u=v/2$ makes the degree-six coefficient at index $i$ equal to the average of the original coefficients with binomial weights $\binom ij/2^i$ for $j\le i$, by binomial expansion. Reversal handles the other half. The code rescales both rows by $2^6$ to use integer entries. Six levels in each coordinate give side $1/64$ and the extra common denominator $64^{12}$. The derivative in $z$ has its Bernstein coefficients given by the adjacent $z$-differences times $6\cdot64$ on each square, as follows by differentiating the basis.

Number the squares from zero in each direction. For indices $(i,j)$ discard a square only if $j>3(i+1)$ or $3i+2j>3\cdot64$. This leaves 2164 squares, a cover possibly extending beyond the triangle. For each square the following checks apply to its intersection with the domain.

* If its upper coefficient is less than $115\cdot10^{-6}$, the value error above puts $\mathcal R$ below the positive extreme in (8). Otherwise check that **all** the derivative coefficients are below $-11\cdot10^{-6}$ both here and in every square in the same $u$ column down to $z=0$. Then $\mathcal R$ is decreasing on the vertical segment from the edge. It cannot exceed its value there.
* If its lower coefficient exceeds $-115\cdot10^{-6}$ the lower bound follows directly. Otherwise require derivative coefficients above $11\cdot10^{-6}$ throughout the same downward column, giving the lower bound from the edge.

Only five upper and five lower cases need the derivative tests. Moving vertically down from a point in the domain stays in the domain. No discarded square interrupts this test. The polynomial estimates use the full squares, while the analytic comparison is used only on real points in the domain. All comparisons pass. This proves (6) everywhere and shows that equality is confined to the edge extrema and their cyclic images.
