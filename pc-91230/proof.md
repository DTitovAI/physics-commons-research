# A sharp plane bound for affine tapers with a transverse chord

Denis Titov · Independent researcher · DTitovAI · solver

Partial result for [Physics Commons PC-91230](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91230). All projections use uniform geometric scattering and all covariances use uniform volume.

## 1. Scope

Let $D$ be a compact planar convex body with interior and $h(x)=h_0+c x$ nonnegative and not identically zero on $D$. Suppose **some segment parallel to the $y$-axis in $D$ meets both supporting lines of minimum and maximum $y$**. Put
$$
 K=\{(x,y,z):(x,y)\in D,\ |z|\le h(x)/2\},
 \qquad \Pi=\{(a,0,b)\}.
$$
The footprint need not be polygonal or symmetric. For instance a disk with any nonnegative affine taper along $x$ qualifies. Let $C$ be the covariance of $K$ and
$$
 F(v)=\frac{|v|\,|\operatorname{proj}_{v^\perp}K|}{\sqrt{v^\top C^{-1}v}} .
$$

**Theorem.** The maximum divided by the minimum of $F$ in $\Pi\setminus\{0\}$ is at most $B$, sharply, where
$$
 A_*(s)=\frac{3s^4+20s^3+62s^2+92s+43}{2(s+2)(s^3+2s^2+3s+4)},
 \quad \beta=B^2=A_*(s_*),
 \quad 4s_*^5+29s_*^4+60s_*^3+26s_*^2-48s_*-51=0,\quad s_*>0.
$$
This also applies to any invertible affine image with the direction plane transported by the linear part. In particular center, whiten and compress normal to the transported plane by any factor in $(0,1)$. This gives the required $I_1=I_2<I_3$ and the ratio in the theorem becomes the actual equatorial flux ratio. Indeed the numerator is the volume increment on adding $[0,v]$ to $K$, hence scales by the absolute determinant, while the denominator is invariant for transported vectors. The inertia is the mass times $\operatorname{tr}(C)I-C$.

The affine reduction, triangle extremizer and constant are due to [Zhang and Cui, proposal #10996, §§3–4, 10–15](https://github.com/DelicateNorman/asteroid-inertia-brightness/blob/a775f4c956c05083e41dfe9d5f1089627cdab597/proof.md). They cover all planes for triangular bases and constant-height prisms. The step here is an upper bound over variable convex footprints at varying affine thickness in the specified plane. [Qian, #12089](https://github.com/QingyunQian/OpenProblemHunter/blob/e034d9a1d4b1f9fb0b17bef49c5ef8f72118540e/problems/astrophysics/PC-091230-chord-envelope/proof.md) bounds the ratio under tests in a **brightest** view. We use the basic chord and third-moment inequalities from that approach. Our affine midpoint is in the vertical view, which may be the dimmest. No midpoint or curvature hypothesis is imposed at the peak. In fact the examples near equality in §6 exceed the $\sqrt{27/10}$ affine-brightest bound.

The unrestricted question, including arbitrary convex solids and arbitrary spin planes, remains open here.

## 2. All inclinations in the plane

Move the spanning chord to $x=0$, rescale $y$ to $[0,1]$ and orient $x$ so $c\ge0$. First assume $c>0$ and the left extent is positive. By scaling $x,z$ we have
$$
 -1\le x\le X,\quad X\ge0,\qquad h=1+u+x,\quad u\ge0,
$$
where both extrema occur. For zero left extent one may take the convex hull of $D$ and a point $(-\epsilon,1/2)$ and add $c\epsilon$ to the original height. For constant height use a positive slope tending to zero with the minimum height held fixed. These approximations preserve the chord. Projection areas, volume moments and the quotient for each fixed pair of directions pass to the limit by convex body continuity (or integration away from boundaries of measure zero).

Write $[l(y),r(y)]$ for the horizontal fibers, so $l\le0\le r$. Set
$$
 A=|D|,\quad H=\int_0^1\frac{h(l)+h(r)}2\,dy=1+u+(A_+-A_-)/2,\qquad J=H/A
$$
with $A_\pm$ the two areas to the right and left. For $(1,0,w)$ the numerator of $F$ is
$$
 H+A\max(1/2,|w|).
$$
Indeed at each $y$ take the range of $z-wx$ on a trapezoid. For $|w|\le1/2$ both extrema use the high end, and beyond that the extrema use opposite ends. The projection scale cancels the length of the direction vector.

Write $E$ for uniform average on $D$. By reflection in $z$, the variance $S=Eh^3/(12Eh)$ of $z$ has no cross terms. Write $V$ for the least mean square residual of $x$ on affine functions of $y$ under volume measure normalized to mass one. Then $(C^{-1})_{xx}=1/V$ by the two by two inverse formula. Define
$$
 p=J\sqrt{V/S},\qquad q=\tfrac12\sqrt{V/S},\qquad v=|w|\sqrt{V/S}.
$$
As the view runs over the plane, brightness divided by $F(e_z)=A\sqrt S$ is
$$
 \frac{p+\max(q,v)}{\sqrt{1+v^2}},\quad 0\le v\le\infty .
$$
Its minimum is $m=\min(1,(p+q)/\sqrt{1+q^2})$ and its maximum is at most $\max(p+q,\sqrt{1+p^2})$, by differentiation on the two pieces.

## 3. If the trough is below the vertical value

Set $T=Eh^3/(Eh)^3$. We use $T\le27/10$. Indeed, by planar Brunn–Minkowski the square root of the upper-tail probability of $h$ is concave up to its maximum and starts at 1. Thus $Eh\ge\max h/3$. Compare the tail with $(1-t/(3Eh))_+^2$. Their integrals agree, and by concavity the difference can only cross from positive to negative, with the tail extended by zero beyond the maximum. Integrating against $3t^2$ gives the stated bound.

In any direction $F\ge |K|/\sqrt{12}$. For a unit direction, the inverse of the quadratic form in the denominator is the least residual variance along that direction after affine prediction from the projection. It dominates the average conditional variance, equal to the integral of cubed chord lengths over the shadow divided by $12|K|$. Jensen gives the claim. Consequently $m\ge1/\sqrt{T}$. Also
$$
 q^2\le 3\left(1-\frac{(Eh^2)^2}{Eh\,Eh^3}\right)\le 3(1-1/T),
$$
by replacing $V$ by the raw variance of $h$ under the mass law and using $Eh^2\ge(Eh)^2$.

If $m<1$, then $p^2+2pq<1$. The squared ratio using the peak bound $p+q$ is $1+q^2<11/3$. Using the other peak bound it is
$$
 \frac{1+p^2}{m^2}=1+\frac{(1-pq)^2}{(p+q)^2}
 \le 1+\frac{T(1-pq)^2}{1+q^2}.
$$
This is at most $11/3$ if $T\le8/3$ or $q\ge1/8$. Otherwise $T\le(\max h/Eh)^2$ implies $\min h<2\max h/3$. The triangles over the spanning chord give $A\ge(1+X)/2=(\max h-\min h)/2$, so $J\le6$. Then $13q\ge p+q\ge1/\sqrt{T}>3/5$, while $p>3/5-1/8$. Thus $1/50<pq<1/2$, and $1+(27/10)(49/50)^2<11/3$. Finally $11/3=A_*(1)<\beta$, by differentiation of $A_*$.

## 4. A finite moment cone when the vertical view is a minimum

We prove the two peak inequalities
$$
 1+p^2\le\beta,\qquad (p+q)^2\le\beta.
 \tag{1}
$$
Together with §3 these suffice. Let $W(x)$ be the $y$-length at $x$. It is concave with maximum 1 at zero. On the left and right use $W(-r), W(Xr)$ for $0\le r\le1$. Ignore the right side when $X=0$. Each profile is a mixture (or a limit of mixtures) of functions equal to 1 up to $\theta$ and dropping linearly to zero at 1, including the constant for $\theta=1$. Indeed interpolate by decreasing concave polygons. Give each downward slope jump at $\theta$ weight $(1-\theta)$ times the jump magnitude, including the initial drop from slope zero, and give the constant the terminal value. These weights reconstruct the polygon and sum to one. Bounded convergence suffices for the moments.

The moment of order $k=0,1,2,3$ of a single such profile is $\sum_{r=0}^{k+1}\theta^r/((k+1)(k+2))$ by integration. In the degree-four Bernstein basis the four moments times 720 thus lie in the convex hull of the five control vectors
$$
 c_{ik}=\frac{720}{(k+1)(k+2)}\sum_{r=0}^{k+1}\frac{\binom{i}{r}}{\binom4r},\qquad 0\le i\le4 .
$$
This uses the binomial expansion of $\theta^r$ in that basis, with the same weights for all four moments. Take product weights for the two sides. For control pair $(i,j)$ put
$$
 m_k=(-1)^k c_{ik}+X^{k+1}c_{jk},\quad d=1+u,\quad a=m_0,\quad b=1440d+Xc_{j0}-c_{i0},\quad g=b+a,
$$
$$
 w=d a+m_1,\quad x=d m_1+m_2,\quad y=d m_2+m_3,\quad
 z=d^3a+3d^2m_1+3dm_2+m_3 .
$$
Here $x,y$ denote moment entries. The actual vector is a convex combination of these 25 vectors and equals
$$
 (720A,1440H,1440(H+A/2),720\int_D h,720\int_D xh,720\int_D x^2h,720\int_D h^3).
$$
Since $V\le(wy-x^2)/w^2$ and $S=z/(12w)$, it suffices to show
$$
 (\beta-1)a^2wz-3b^2(wy-x^2)\ge0,\qquad
 \beta a^2wz-3g^2(wy-x^2)\ge0.
 \tag{2}
$$

## 5. Exact certificate for (2)

This step is computer assisted. The accompanying [check.py](check.py) uses only integers and rational numbers. Run it with Python 3 and assertions enabled. Here are the finite assertions and why they imply (2).

Polarize each of $a^2wz,b^2(wy-x^2),g^2(wy-x^2)$ on four vectors, obtaining $L,R,Z$ respectively, with a common factor 12. For instance for $L$ choose two slots for $a$, then use $w_i z_j+w_j z_i$ on the other two. For $R$ put $b$ in the chosen slots and use $w_i y_j+w_j y_i-2x_i x_j$ on the others. For $Z$ replace $b$ by $g$. Sum over the six choices. Taking the expectation on four independent draws of the control pair recovers twelve times the corresponding quartic. Thus the correct multiplicities of ordered draws are retained even though the program loops over just $\binom{28}4=20475$ multisets.

All coefficients below are in $X^i u^j$, $0\le i\le8,0\le j\le4$. The script computes packed polynomial values with $u=2^{128}, X=u^5$, then extracts balanced digits. The degrees follow from the vector formulas. The absolute coefficient sum of any vector entry is below $10^5$ (use $c_{ik}\le720$). Even $12\cdot 2\cdot 10^6(10^5)^4<2^{127}$, so no carry can change a coefficient. Negative intermediate integers are allowed.

* $L$ has nonnegative coefficients. Use $\beta_0=366978/100000<\beta<366979/100000$ as checked below.
* In $\beta_0 L-3Z$ all coefficients are nonnegative except possibly $(6,2)$. In each of the 245 cases of a negative coefficient its square is bounded by four times the product at $(5,3)$ and $(7,1)$. These three terms have nonnegative sum by the arithmetic-geometric mean inequality.
* In $(\beta_0-1)L-3R$ all terms of positive $X$-degree have nonnegative coefficients. At degree zero the four **left** indices alone matter. All coefficients there are nonnegative apart from the groups handled together below.

Let $L_i,R_i$ denote the degree-zero polynomials for a multiset with $i$ copies of left index 4 and $4-i$ copies of left index 0, $i=0,1,2$. Set $D_i=(\beta-1)L_i-3R_i$. With left marginal weights $a_0,a_4$ these groups contribute
$$
 a_0^4D_0+4a_0^3a_4D_1+6a_0^2a_4^2D_2.
$$
Here $D_2$ has nonnegative coefficients. To show the quadratic after factoring out $a_0^2$ is nonnegative, we verify
$$
 D_0\ge0,\qquad P=3D_0D_2-2D_1^2\ge0.
$$
Put $s=u/(1+u)$ and write $A_*(s)=N(u)/D(u)$ by clearing $(1+u)^4$. Its derivative in $s$ has the sign of the negative of the displayed quintic in §1, since the remaining factor is strictly positive. Descartes' rule and evaluation at zero and one give a unique maximum at $s_*\in(0,1)$. With $u_*=s_* /(1-s_*)$ we have the following exact checks.

1. $(N-D)L_0=3D R_0$, so $D_0=L_0(\beta-A_*(s))\ge0$ with a double zero at $u_*$. All $L_i$ have positive coefficients.
2. $(N-D)L_1-3D R_1$ is divisible by the quintic after substitution and clearing $(1+u)^5$. Thus $D_1(u_*)=0$ and $P$ has at least a double zero there.
3. Bracket $u_*$ in $[13.6,13.7]$ and bisect 28 times using the quintic. The positive coefficients of $N,D$ give the stated rational enclosure of $\beta$ by opposite endpoints. With this enclosure, interval arithmetic on the coefficients of $P$ gives, from constant term upward, seven positive signs, one negative and one positive. Descartes' rule allows only two positive roots counted with multiplicity. The double zero accounts for both. Since $P(0)>0$, this proves the claim.

This proves (2) for the whole moment hull without assuming a true profile can realize each control vector.

## 6. Sharpness and scope of the extension

Take the triangle with vertices $(-1,1/2),(0,0),(0,1)$ and $u=u_*$. Its left profile is the linear one ($i=0$), $X=0$ and reflection makes the raw variance exact. The first inequality of (1) is equality by the triangle identity. The second gives $2pq+q^2\le1$, so $v=1/p$ lies in the outer piece and gives $\sqrt{1+p^2}=B$. As the vertical ratio is 1 and the total ratio is at most $B$, this realizes equality.

Cut off a small positive portion of the tip by $x\ge-1+\epsilon$. The new footprints are quadrilaterals with nonconstant height and keep the spanning chord. Their ratios tend to $B$ by continuity, thus eventually exceed even $\sqrt{11/3}$. They are outside both the prism bound and the three-parallel-segment construction of the proposal. Indeed each has eight extreme vertices whereas three segments give at most six. Qian's sufficient tests cannot cover this entire sequence either. The normalized brightest-view quantity in that proof is at least the ratio, tending to $B$, and is therefore eventually above $\sqrt{27/10}$. For the curvature test one can also see the obstruction directly. In an outer-piece oblique view with $w>1/2$, at fixed interior $y$ with $l<r$ the line $z=wx+b$ clips the two sloping faces and the two ends. At an interior value of $b$ where one endpoint switches between an end and a sloping face while the other endpoint is affine, the midpoint Jensen defect equals half the chord-length defect in absolute value. Such a switch is unpaired whenever $w(r-l)\ne(h(l)+h(r))/2$. On the triangular sides of the cut footprint $r=0$ and $l$ varies, so such a slice exists. This gives curvature parameter 1, invariant under affine transport of a view (an affine term in the midpoint cancels). At the triangle the maximum occurs strictly outside the inner piece since $q>0$ and $2pq+q^2\le1$ imply $pq<1$, and the actual horizontal value is strictly below $B$ by the strict second certificate there. The same holds for sufficiently small cuts. Either sign of tilt is equivalent by reflection.

The calculation controls an infinite family containing the sharp example. There is no deduction that a general extremizer must have an affine height, a spanning chord of the type assumed here or this observation plane.
