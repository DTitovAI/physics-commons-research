# A directional work estimate and unrestricted rotational existence for a 3D Coulomb step

Denis Titov · Independent researcher · [PC-90176](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90176)

## 1. Results

Use the geometry and data of [the posted problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1955). There is one rigid obstacle on a flat disk in a smooth bounded three-dimensional body. The boundary is flat in a neighborhood of the **closed** disk. The positive-area clamp is separated from it. The elastic material is homogeneous and isotropic, with $\mu>0$ and $3\lambda+2\mu>0$. Put

$$
 d=\frac{\lambda+2\mu}{\mu},\qquad r=1/d\in(0,3/4),\qquad k=2(1-r).
$$

Take the loads of the question, $X=H^{1/2}(D)$, gap $g\in X$, reference displacement $w\in X^2$, and constant $f\ge0$. With the question's space $V$, outward scalar normal, elastic form and loading, the desired pressure $p\in X^*$ is nonnegative. The desired displacement minimizes

$$
 \tfrac12 a_{\rm el}(v,v)-\ell(v)+\langle p,v_n\rangle
       + f\langle p,|v_t-w|\rangle
$$

over $V$ with that pressure frozen. We also require $u_n\le g$ a.e. and $\langle p,g-u_n\rangle=0$.

**Theorem A.** Such a pair exists for every data set above if $f\le (11/5)d$.

**Theorem B.** For every finite $f$ such a pair exists if the body, clamp and data are invariant under all rotations around the disk axis, using the vector action on vector data. An equivariant displacement and an invariant pressure can be chosen. Tangential motion may have an azimuthal component.

The sufficient bounds in [Zhang and Cui's accompanying argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/b4be500849236655a16ba438a1f5c35e87edb49b/contact/existence.md) are $f<\sqrt3\,d$ and, under rotations, $f<2S d$ with $2S\simeq2.18844$. Their [radial sharpness calculation](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/b4be500849236655a16ba438a1f5c35e87edb49b/contact/radial.md) precludes reaching even Theorem A by the dominated mixed-product sign alone. Here the friction law gives an additional directional work inequality. For Theorem B the full elastic work excludes concentration at the fixed point. The general arbitrary-friction question remains open in this argument.

## 2. Approximation with local signs

The trace onto $X\times X^2$ has a bounded right inverse by extension from the disk, cutoff in the flat neighborhood away from the clamp and the trace lifting theorem. Korn's inequality gives coercivity. Fix a lift $U$ of $(g,w)$.

For $\epsilon>0$ and $z\in L^2_+(D)$ minimize

$$
 \tfrac12 a_{\rm el}(v,v)-\ell(v)
    +(2\epsilon)^{-1}\|(v_n-g)_+\|_2^2
    +f\int_D z|v_t-w|.
$$

There is a unique minimizer by coercivity and convexity. Comparison with $U$ bounds its $V$ norm independently of both parameters. The map $z\mapsto (v_n-g)_+/\epsilon$ is continuous and compact into $L^2$ for fixed $\epsilon$. The functionals change uniformly on bounded sets as $z$ varies in norm, so uniform strong convexity gives continuity of the minimizer. Trace into $L^2(D)$ is compact. The map preserves a sufficiently large closed ball intersected with the positive cone. Schauder yields a fixed point $p_\epsilon$. For Theorem B use the invariant subspace, preserved by uniqueness of each minimizer.

Take $\epsilon_j\downarrow0$, denote the solutions by $u_j,p_j$, and put $s_j=(u_j)_t-w$. Use $q_j$ for the **physical tangential traction divided by $d$**, with compressive normal traction $-p_j$. The optimality conditions are

$$
\begin{split}
 a_{\rm el}(u_j,v)&=\ell(v)-\langle p_j,v_n\rangle+d\langle q_j,v_t\rangle,\\
 p_j&=((u_j)_n-g)_+/\epsilon_j,\qquad |q_j|\le (f/d)p_j,\\
 d q_j\cdot s_j&=-f p_j|s_j|,\qquad
       (q_j\cdot y)(s_j\cdot y)\le0\quad(y\in\mathbb R^2).
\end{split} \tag{1}
$$

The weighted norm on $L^2$ is the support function of the closed convex set $|\tau|\le f p_j$. Its subgradients are pointwise maximizers. Apply the convex chain rule to the continuous norm term. In particular $q_j\in L^2$, and (1) makes $u_j$ the minimizer with $p_j$ frozen in the original functional too.

Lifting normal and tangential components separately bounds $(p_j,q_j)$ in $X^*\times(X^2)^*$. Pass to weak limits $p,q,u$ there and in $V$. Put $s=u_t-w$. We have $u_n\le g$ by the penalty bound and compact trace. The weak equation passes to the limit. Use zero extension of dual elements to $\mathbb R^2$ by the adjoint of restriction. Pressure is a finite positive measure on $\overline D$, without atoms by the energy identity below. We have $|q|\le(f/d)p$ as measures, by testing on smooth fields. The fields $p_j,q_j$ are bounded in total variation and converge weak-star as measures.

We use representatives of $X$ in $L^1(p)$ defined by smooth approximation. Indeed $\int|\phi|\,dp\le C\|p\|_{X^*}\|\phi\|_X$ for smooth $\phi$, since absolute value preserves the fractional norm bound. For smooth functions the integral of the absolute value equals the pairing, by smooth Lipschitz regularization of the modulus and dominated convergence for the fractional seminorm. This extends by density, also for vectors and $q$. The norm map is continuous in $X$ by the difference-quotient argument in [the earlier existence proof](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/b4be500849236655a16ba438a1f5c35e87edb49b/contact/existence.md). Thus $g-u_n$ is nonnegative also in this representation, and multiplication by smooth cutoffs is consistent.

## 3. Surface operators

Write
$$
 K(x)=|x|^{-1},\qquad L(x)=-x/|x|^2,\qquad
 A=\frac{\lambda+2\mu}{2\mu(\lambda+\mu)}.
$$
For planar frequency $\xi\ne0$, let $n=\xi/|\xi|$ and take a unit vector $e$ perpendicular to $n$. Use the Fourier convention with exponential $\exp(-i x\cdot\xi)$. Define $\mathcal C$ by the symbol $(2\pi/|\xi|)(I+(k-1)ee^T)$. The symbols of $K,L$ are $2\pi/|\xi|,2\pi i n/|\xi|$ respectively. Use $L*q=\sum_i L_i*q_i$ for vector input.

Up to terms converging strongly in $X$ componentwise, the traces are
$$
 (u_j)_n=\frac A{2\pi}(-K*p_j+L*q_j),\qquad
 (u_j)_t=\frac{Ad}{2\pi}(\mathcal C q_j+r^2 L*p_j). \tag{2}
$$

For clarity, the half-space traction matrix in longitudinal and vertical coordinates for $\xi=(|\xi|,0)$ is
$$
 \frac{2|\xi|\mu}{\lambda+3\mu}
 \begin{pmatrix}\lambda+2\mu&-i\mu\\i\mu&\lambda+2\mu\end{pmatrix}.
$$
Here the displacement amplitudes at $z=0$ are the inputs and Cartesian tractions $(d\widehat q_1,\widehat p)$ are the outputs. This is the matrix in [the prior compliance derivation](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/b4be500849236655a16ba438a1f5c35e87edb49b/contact/elasticity.md). Inversion gives $A/|\xi|$ on the diagonal and $\pm iAr/|\xi|$ off diagonal. Negate the vertical displacement for the outward normal. The transverse compliance is $1/(\mu|\xi|)=Ak/|\xi|$, giving (2). In particular $r^2$ occurs because of the traction scaling.

The compact remainders in (2) include the fixed load. As in the cited localization argument, the half-space displacement from bounded supported dual data is bounded locally in $H^1$. At high frequencies integrate the gradient bound $C(1+|\xi|z)e^{-|\xi|z}(|\widehat p|+|\widehat q|)$ in squared norm over depth. At low frequencies the supported transforms are bounded and $1/|\xi|$ is locally integrable. A spatial cutoff equal to one around $\overline D$ gives residuals in the weak equation involving either the field times a test derivative or its first derivative times the test, with smooth coefficients. Rellich compactness or its adjoint gives a compact map to $V^*$ in both cases. Invert the coercive form and trace. This deals with the disk rim as well.

Use the real quadratic and mixed forms
$$
 P(p)=\int p(K*p),\qquad M_i(p,q)=\int p(L_i*q_i),\qquad M=M_1+M_2 .
$$
For any unit tangent-plane vector $y$ define
$$
 W_y(p,q)=\int(q\cdot y)(\mathcal Cq\cdot y)-r^2 M_y(p,q),
$$
where $M_y$ denotes the mixed term in direction $y$. The minus sign uses oddness of $L$. In Fourier variables all forms use measure $d\omega=d\xi/(2\pi|\xi|)$, with multipliers $1,i n_i,I+(k-1)ee^T$ respectively for $K,L_i,\mathcal C$. Thus $P(p)=\int|\widehat p|^2\,d\omega$ is equivalent to the squared dual norm on the closed disk. The upper bound at low frequency follows by testing against cut-off plane waves, and the high-frequency comparison is immediate.

For positive pressures this agrees with the double measure integral, by the positive Gaussian mixture for $1/|x|$. Thus no point has positive mass. All components of the kernels in (2) are continuous off zero and bounded by $C/|x|$. In fact the $ee^T$ part with multiplier $2\pi/|\xi|$ has kernel $xx^T/|x|^3$ by differentiating $|x|$ twice and using $\Delta|x|=1/|x|$. There is no polynomial ambiguity by homogeneity. For dominated pairs all integrals converge absolutely and agree with the Fourier forms, by smoothing both fields with the same compact radial approximate identity. The smoothed kernels remain bounded by $C/|x|$ uniformly, by scaling near zero and direct estimation elsewhere. See also [the original energy formulas](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/b4be500849236655a16ba438a1f5c35e87edb49b/contact/energy.md).

## 4. Defects as measures

For each of the forms above put a continuous weight $\psi$ on its first factor and take the limit for $(p_j,q_j)$ minus the value for $(p,q)$. Write $\mathsf P,\mathsf M,\mathsf W_y$ for these differences as signed measures on $\overline D$. Pass to one subsequence throughout. The total variations are bounded by a constant times the bounded pressure energies. Angular dependence of $W_y$ is quadratic, so finitely many coefficients suffice. For every smooth cutoff $\chi$ the defect on $\psi=\chi^2$ is also the difference obtained with **both** factors multiplied by $\chi$. Indeed the difference kernel contains $\chi(x)(\chi(x)-\chi(x'))$, making it bounded near the diagonal. Discard a small diagonal strip, pass by weak-star convergence of product measures away from it, then shrink the strip. The omitted masses are controlled by $p_j\otimes p_j$ and the limit puts zero mass on the diagonal. In particular $\mathsf P\ge0$ by weak lower semicontinuity.

Let $\mathsf N$ denote the limit of $p_j((u_j)_n-g)$ and $\mathsf T_y$ the limit of $(q_j\cdot y)(s_j\cdot y)$, as measures. The preceding bounds, (2) and duality for the compact terms show boundedness (the densities have fixed signs). Testing first against smooth weights gives
$$
 \begin{split}
 0\le\mathsf N&=(u_n-g)p+\frac A{2\pi}(-\mathsf P+\mathsf M),\\
 0\ge\mathsf T_y&=(s\cdot y)(q\cdot y)+\frac{Ad}{2\pi}\mathsf W_y .
 \end{split} \tag{3}
$$

In particular $\mathsf M\ge\mathsf P$. At almost every point for a common dominating measure one can choose $y$ perpendicular to the limiting slip $s$, so the density of $\mathsf W_y$ there is nonpositive. More precisely use the sum of $p$ and total variations of all the finitely many coefficients in (3) and of $\mathsf P,\mathsf M$. Take densities first for a countable dense set of fixed directions, then by continuity for all directions on one full-measure set. Set $s=0$ where the density of $p$ vanishes. This avoids multiplying a Sobolev trace by a varying direction before passing to the limit.

It suffices to show $\mathsf P=0$. Indeed then $p_j\to p$ in $X^*$ since $P$ is a squared Hilbert norm. The mixed defect has zero total by continuity in the first factor and weak convergence of the second. Equation (3) gives complementarity. Also the frozen functionals converge uniformly on bounded sets of $V$, by the bound on the fractional norm of $|v_t-w|$. Uniform strong convexity gives convergence of the minimizers to the unique frozen minimizer for $p$, as required.

## 5. A directional inequality on the full plane

Write $F_*=11/5$ and $c_*=999/1000$. In any orthonormal axes $x,y$ in the plane we claim
$$
 M(p,q)-h W_y(p,q)\le c_* P(p)
 \qquad(p\ge0,\ |q|\le F_* p) . \tag{4}
$$
Here $h>0$ is specified in the table below, and compact support and finite energy are understood. First prove (4) for smooth densities. We use the two different descriptions of the same forms, first along lines and then at Fourier frequencies.

### 5.1 The line bound

Parameterize unoriented lines by direction $e$ over an angle interval of length $\pi$ and signed offset along the chosen perpendicular, using angle times offset as measure $d\ell$. For the kernel $1/|x-x'|$, integrating over ordered pairs of points is precisely integrating first over two arclength coordinates on the same line, then over these lines. Indeed write $x'=x+\tau e$ with signed $\tau$ and area Jacobian $|\tau|$. Let $m_\ell=\int_\ell p$. Then $P=\int m_\ell^2 d\ell$.

On a positive-mass line sample the point $x'$ according to $p/m_\ell$ with arclength as reference. Use $X_\ell$ equal to twice its cumulative probability from the negative end minus one. This is uniform on $[-1,1]$ even if the density vanishes on some intervals. Write $v=q/p$ on the support, $z=\mathbb E_\ell v$. Because $L(x-x')=(x'-x)/|x-x'|^2$, the line contribution to $a M_x+b M_y$, divided by $m_\ell^2$, is
$$
 \mathbb E_\ell[X_\ell V_e\cdot v],\qquad V_e=(a e_x,b e_y).
$$
Here $a,b$ are positive weights and $D_e=|V_e|$.

For any vector $\lambda$,
$$
 \mathbb E_\ell[X_\ell V_e\cdot v]+\lambda\cdot z
 \le F_* D_e\int_0^1\sqrt{t^2+|\lambda|^2/D_e^2}\,dt
 \le F_* D_e\,\coth(2)/2+F_*|\lambda|^2/D_e .
$$
The first bound pairs opposite values of $X_\ell$ and uses concavity of the square root. For the second, the maximum of $\int_0^1\sqrt{t^2+c^2}\,dt-c^2$ for $c\ge0$ occurs at $c=1/\sinh(2)$ by differentiation and equals $\coth(2)/2$. Choose $\lambda=D_e z/(2F_*)$. This subtracts $D_e |z|^2/(4F_*)$ from the constant term.

For any bounded even line weight $B(e)$ and scalar density $b_0$, the Fourier slice identity gives
$$
 \int B(e)\left|\int_\ell b_0\right|^2 d\ell
 =\int B(e)|\widehat b_0(\xi)|^2\,d\omega,\qquad e\perp\xi .
$$
Indeed the one-dimensional Fourier transform in offset restricts the two-dimensional transform to the normal line. Use Plancherel and signed polar coordinates. Use this identity with $p$ and each component of $q$ **after** bounding the odd line term. No identification of the odd term line by line with its Fourier transform is needed. This gives
$$
 aM_x+bM_y\le
 \int\left(\tfrac12 F_* D_e\coth(2)|\widehat p|^2
                -\frac{D_e}{4F_*}|\widehat q|^2\right)d\omega . \tag{5}
$$

### 5.2 A rational certificate

Use the following parameters. At the shared endpoint either row works.

| $r$ | $a$ | $b$ | $h$ |
|---|---:|---:|---:|
| $[0,2/5]$ | $4/5$ | $7/10$ | $1/3$ |
| $[2/5,3/4]$ | $3/4$ | $7/10$ | $3/8$ |

Put $\sigma=n_y^2=e_x^2$, $m=(a+b)/2$, and
$$
 t=\frac{a\sigma+b(1-\sigma)}{4F_*},\qquad
 U_0=\frac{m^2+a^2\sigma+b^2(1-\sigma)}{2m},\qquad
 C_0=519/500 .
$$
Thus $4F_*t\le D_e\le U_0$ by the quadratic mean and the square $(m-D_e)^2$. Also $\coth(2)<C_0$ since the exponential series for $e^4$ through degree nine exceeds $1019/19$.

Add $(1-a)M_x+(1-b+h r^2)M_y$ to (5) and subtract $h\int q_y(\mathcal Cq)_y$. With $u_0=1-a,\ v_0=1-b+h r^2,\ o=h(1-k)$, set
$$
 w_0=(u_0 n_x,v_0 n_y)^T,\quad
 B_0=t+h(\sigma+k(1-\sigma)),\quad
 H=\begin{pmatrix}t&o n_xn_y/2\\o n_xn_y/2&B_0\end{pmatrix}.
$$
The right hand side is now bounded by the integral of
$$
 (F_* C_0 U_0/2)|\widehat p|^2+
 \operatorname{Re}(i\overline{\widehat p}\, w_0^T\widehat q)-\widehat q^*H\widehat q .
$$
In particular the off-diagonal uses $e_x e_y=-n_x n_y$. For positive definite $H$ the last two terms are at most $|\widehat p|^2 w_0^T H^{-1}w_0/4$ by completing the square.

Here are exact checks of both needed inequalities. Define
$$
 \begin{split}
 D_0&=t B_0-o^2\sigma(1-\sigma)/4,\\
 D_1&=4(c_*-F_* C_0 U_0/2)D_0
     -B_0(1-\sigma)u_0^2-t\sigma v_0^2+o u_0 v_0 \sigma(1-\sigma).
 \end{split}
$$
On each row, rescale $r$ affinely from $[0,1]$ to that row's interval. The two polynomials have bidegree at most $(4,3)$ in the rescaled variable and $\sigma$. The minima among their respective 20 tensor Bernstein coefficients are

| row | $D_0$ | $D_1$ |
|---|---:|---:|
| first | $89/2376$ | $575653/594000000$ |
| second | $329/15488$ | $31483431/574914560000$ |

These small expansions can be checked by substituting each power $x^i$ with coefficients $\binom ji/\binom mi$ for $0\le j\le m$ at degree $m$ in each variable, zero for $j<i$. See [exact replay](check.py). Since the tensor basis is nonnegative and sums to one, $D_0=\det H>0$ and $D_1>0$. This proves (4) for smooth fields. Convolution by a common positive approximate identity preserves domination and converges in the energy norms, extending (4) to the stated measures.

### 5.3 Localizing without assuming domination of differences

In applying (4) we cannot subtract two inequalities or assume domination of $q_j-q$ by $p_j-p$. For any smooth nonnegative $\chi$ partition its support by smooth nonnegative $\chi_i$ with $\sum_i\chi_i^2=\chi^2$ and diameters at most $\delta$ (normalize a finite family of bumps by the square root of their sum of squares and multiply by $\chi$). Apply (4) to each $(\chi_i p_j,\chi_i q_j)$, add, and let $j\to\infty$ at fixed partition. By Section 4 the defect of the sum is exactly the defect tested against $\chi^2$. The remaining limiting-field terms have absolute sum bounded by
$$
 C\|\chi\|_\infty^2
 \iint_{|z-z'|\le\delta} |z-z'|^{-1}\,dp(z)dp(z'),
$$
using $\sum_i\chi_i(z)\chi_i(z')\le\|\chi\|_\infty^2$. This tends to zero. Thus as measures
$$
                  \mathsf M-h\mathsf W_y\le c_*\mathsf P .
$$
Testing squares suffices by uniform approximation of continuous nonnegative square roots. Use the common density version of (3). At each such point choose $y$ perpendicular to $s$. In densities, $\mathsf P\le\mathsf M\le\mathsf M-h\mathsf W_y\le c_*\mathsf P$. Since $c_*<1$, this gives $\mathsf P=0$ and proves Theorem A.

## 6. Rotations and arbitrary friction

We give an independent conclusion from Sections 2–4 without (4). Use the invariant approximations. The scalar $p_j$ is rotation invariant. This suffices for the next averaging, even for a tangential field with azimuthal component.

For any smooth radial test $\psi$ supported away from radius zero, one has $\int\psi\,d\mathsf M=0$. Indeed use the first-factor convention of Section 4. Let $\alpha_j$ be the radius pushforward of $p_j$ and $\beta_j$ that of the radial component of $q_j$, with arbitrary value at the origin. The weighted mixed term equals
$$
           \int_{\tau<\rho}\psi(\tau)\,\frac{d\alpha_j(\tau)d\beta_j(\rho)}{\rho}.
$$
The mean over $|x|=\tau$ of $(x'-x)/|x'-x|^2$ for $|x'|=\rho$ is zero for $\rho<\tau$ and $x'/\rho^2$ for $\rho>\tau$. This follows by differentiating the circular average $\log\max(\tau,\rho)$ in $x'$, as in [the radial calculation](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/b4be500849236655a16ba438a1f5c35e87edb49b/contact/radial.md). The limiting $\alpha$ has no atom. Positive mass on a circle would be uniform there by invariance and have infinite $K$ energy, including at the rim. The origin is already excluded. Away from zero the two pushforwards converge weak-star. The integrand is bounded on the region of interest. Delete a strip about the diagonal, using $|\beta_j|\le(f/d)\alpha_j$ and weak convergence of $\alpha_j\otimes\alpha_j$ to bound the limsup on the closed strip. Its limit tends to zero with the width. The same formula holds for the limiting fields. This proves the assertion.

Since $0\le\mathsf P\le\mathsf M$, radial cutoffs suffice to show that both measures are supported at the origin. We now exclude even this last possibility for the actual approximation.

Let $\mathsf E$ be a subsequential weak-star limit on $\overline\Omega$ of the positive bulk measures
$$
 \sigma(u_j-u):\varepsilon(u_j-u)\,dx .
$$
For any smooth scalar $\phi$ on the closed body test (1) with $\phi(u_j-U)$, where $U$ is the lift from Section 2. Subtract the weak limiting equation tested with $\phi(u-U)$. Terms with $\nabla\phi$ converge by strong $L^2$ convergence in the body and weak stress convergence. Consequently, as measures on the closed body with surface terms supported on the disk,
$$
 \mathsf E=-\mathsf N + d(\mathsf T_{e_1}+\mathsf T_{e_2})
               +(u_n-g)p-d\,s\cdot q .
$$
The first two terms on the right are nonpositive. The last two have no atom at zero by the $L^1(p)$ representation. Hence $\mathsf E(\{0\})=0$.

To transfer this to pressure, let $\chi$ be a fixed smooth cutoff on the body, supported near the closed disk. For $\zeta\in X$ lift $(\zeta,0)$ to $v\in V$ with norm at most $C\|\zeta\|_X$. Subtract the two weak equations and test on $\chi v$. Then
$$
 \|\chi(p_j-p)\|_{X^*}
 \le C'\|\chi\,\varepsilon(u_j-u)\|_{L^2(\Omega)}+o_j(1).
$$
The constant $C'$ is independent of $\chi$ and the error is for each fixed $\chi$. Indeed the term with $\nabla\chi$ tends uniformly to zero on bounded sets of liftings, by compactness into $L^2$ and weak stress convergence. Using the energy norm equivalence, positivity of the elastic tensor and Section 4 gives
$$
 \int\chi^2\,d\mathsf P=\lim_j P(\chi(p_j-p))
 \le C''\int\chi^2\,d\mathsf E .
$$
Let cutoffs bounded by one and equal to one at the origin shrink to it **after** the sequence limit. Thus $\mathsf P(\{0\})=0$, proving Theorem B.

## 7. Limitation of the directional estimate

For a check on scope let $p$ be unit density on the unit disk and $q=F\operatorname{sign}(x_1)p e_1$. Here $W_{e_2}=0$. The circular average used above gives the mixed field of the pressure at $x'$ inside the disk as $\pi x'$, in the convention $\int L(x-x')\,dp(x)$. Thus $M=4\pi F/3$. Integrating the squared chord lengths gives $P=16\pi/3$. Consequently $M/P=F/4$. At $F\ge4$ no bound (4) with $c_*<1$ is possible for all dominated fields with that cap, even allowing arbitrary $h$. This example tests the inequality only. The fields have not been made into a contact solution or an approximation satisfying (1).

For general geometry and data the argument still needs control of concentrations for unrestricted friction. Neither a necessary threshold nor nonexistence, uniqueness or continuous-time evolution is asserted.
