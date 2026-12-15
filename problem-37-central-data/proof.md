# A causal elastic star with a certified compactness and an exact inverse problem

**Scope and attribution.** See [central data](central-data.md) for the sharp jet result and [source comparison](sources.md) for the earlier observation of discriminant invariance in Physics Commons #778.

**Partial result for [OpenPhysics-Bench 37](https://openrsi.foundation/openrsi-physics/#task-elastic-star-compactness).** Use its central normalization, radial stability convention and units. Denote the three squared principal particle densities by $X_i$, the elementary symmetric functions by $e_i$, and write
$$
 F_0=a+b e_1+c e_2+d e_3,\qquad
 (a,b,c,d)=(16820,-8547,17300,6921)/50000.
$$
All numbers in this law are exact. In particular $F_0(1,1,1)=1$. The [input](submission/star.json) uses one coefficient per distinct monomial of an orbit.

**Theorem.** There exists a regular equilibrium for this law, with nonnegative pressures, dominant energy condition, all acoustic squared speeds in $(0,1]$ in every direction and strictly positive lowest radial squared frequency. Its compactness satisfies
$$
             0.39003570219 < M/R < 0.39003570221 .
$$
Fix the complete profiles of density and both pressures of this star, as functions of areal radius, with the same central normalization. Among symmetric polynomials of total degree at most six, the laws realizing these profiles with squared speeds in $[0,1]$ are **exactly**
$$
 F_\lambda=F_0+\lambda\prod_{i<j}(X_i-X_j)^2,\qquad
 -\ell_*\le\lambda\le0,\qquad
 \ell_*=\frac{b+c u_R}{4v_R(v_R-u_R)^4}
 \in(0.00004910335,0.00004910338),
$$
where $u_R,v_R$ are the squared radial and tangential densities at the surface. All have the same radial stability. Exclude the left endpoint if all speeds must be strictly positive. This classification concerns the continuum constitutive conditions, without input-format restrictions on real numbers. Only observable profiles from this one star are required.

The comparison in [Alho, Natário, Pani and Raposo (2022)](https://arxiv.org/abs/2202.00043) is approximately 0.389 for a radially stable causal star in their scan. The objective here is the unrestricted maximum within the specified polynomial class. This construction supplies a lower bound and an inverse theorem. We make no numerical record or global optimality claim.

## 1. A regular central value problem

Use the spherical equations and elastic pulsation framework of [Alho et al. (2024), equations 149 and 178–181](https://arxiv.org/abs/2307.03146), in the units of the [benchmark](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/elastic-star-compactness) with mass equation $m'=r^2\rho$. Set $x=r^2,\ h=m/r,\ g=1-2h$ and write the state as $(u,v,v)=(\delta^2/\eta^{4/3},\eta^{2/3},\eta^{2/3})$. Use radial pressure $p$ in place of $u$. Direct differentiation gives
$$
 A=b+2cv+dv^2,\quad B=a+2bv+cv^2,\quad
 \rho=Au+B,\quad p=Au-B,\quad u=(p+B)/A,
 \quad q=p_t-p=2(v-u)(b+cv).
$$
The responses $D=\delta p_\delta,E=\eta p_\eta,J=\delta q_\delta,K=\eta q_\eta$ are
$$
 D=\rho+p=2Au,\quad E=(-2D+4v(u(c+dv)-b-cv))/3,\quad
 J=-4u(b+cv),\quad K=(8u(b+cv)+4v(b+2cv-cu))/3.
$$
Define
$$
 P=(h+xp)/g,\quad M_1=x\rho-h,\quad S=2q-DP,\qquad
 T=4(J-q)^2/D+2q-6K-4S+(6q-S)P-2Dpx/g.
$$
Let $\zeta=r^3 z$ and $\chi$ be the displacement and traction at zero frequency, with $z(0)=1,\ \phi(0)=0,\ r\phi'=P$. Introduce $W=\sqrt{g}\exp(-3\phi)\chi/z$. Then $y=(p,v,h,W)$ satisfies $x\,dy/dx=f(x,y)$, with
$$
 f=\left(S/2,\ v(\sqrt{u/(vg)}-1),\ M_1/2,\
 ((3+6E/D-3P-M_1/g)W-W^2/D-T)/2\right).
$$
Indeed the first three components follow from equilibrium, the material volume equation and mass conservation. For the fourth use $r z'/z=-3(1+E/D)+W/D$ and $r\chi'=3E\chi/D-e^{3\phi}Tz/\sqrt g$. At $x=0$ take $y_0=(2A(1)-1,1,0,3(D_0+E_0))$. Then $u=1$, $K=-J$, $E=2J/3$ and $f(0,y_0)=0$ exactly. The construction below proves existence with $y=y_0+O(x)$. Consequently $P$ and the logarithmic derivative of $z$ are $O(x)$ at the centre. Integrating them recovers finite $\phi$ and strictly positive $z$ over the full finite star. Recovering $\chi$ gives the regular central condition and $\chi(R)>0$.

For clarity, put $\alpha=3E/(rD)$, $\beta=r^2\sqrt g\, e^{-3\phi}/D>0$ and $\gamma=-e^{3\phi}T/(r^4\sqrt g)$. The radial system for a mode $(U,V)$ has
$U'=-\alpha U+\beta V$, $V'=\alpha V+(\gamma-\omega^2 w)U$ with positive weight $w$ (the frequency term of the elastic pulsation equation). Its zero mode is $(\zeta,\chi)$. For a regular eigenfunction with $V(R)=0$, integration by parts yields
$$
 \omega^2\int_0^R w U^2 dr
 =\int_0^R ((U'+\alpha U)^2/\beta+\gamma U^2)dr
 =\int_0^R \zeta^2((U/\zeta)')^2/\beta\,dr+
     \frac{\chi(R)}{\zeta(R)}U(R)^2 .
$$
The central boundary term tends to zero since both displacements are $O(r^3)$ and the regular reference mode has $\zeta/r^3\to1$. Equality at zero on the right would require $U$ proportional to $\zeta$ and $U(R)=0$, hence the trivial mode. This proves strict positivity for the fundamental radial mode. No claim about nonradial gravitational stability is intended.

## 2. Identification from this one star

For an arbitrary regular law compatible with those profiles the mass and $g$ are fixed. The stress definition implies
$$
 d\rho=\tfrac12(\rho+p)d\log u+(\rho+p_t)d\log v .
$$
With $s=\log(u/v)$ the volume equation therefore gives
$$
 x s'=\frac{2x\rho'}{\rho+p}
 -\left(1+2\frac{\rho+p_t}{\rho+p}\right)
    (e^{s/2}/\sqrt g-1),
$$
where primes here are $x$ derivatives. The difference of two such solutions has nonincreasing absolute value on $x>0$, since the coefficient of the increasing exponential has negative sign. Both have limit $s=0$ at the centre. Hence $s$ is fixed. The equation $x(\log v)'=e^{s/2}/\sqrt g-1$ then fixes $v$ since $v(0)=1$. This establishes identifiability of the strains before any polynomial argument.

Consider the 23 symmetric monomial sums of total degree at most six in three variables. Restrict each to $(u(x),v(x),v(x))$ for this solution. Omitting the orbit $(0,2,4)$, the determinant of the 22 rows of coefficients of $x^0,\dots,x^{21}$ lies in $(3.2586,3.2587)\,10^{-166}$ with the ordering in [verify.py](verify.py). The enclosure is certified below, without a floating-point rank tolerance. A second test [rank.py](rank.py) uses a different set of variables and exact finite-field arithmetic. Put $w=\sqrt{u/(vg)}$, so $u=w^2vg$. Use the equations
$$
 xv'-v(w-1)=0,\qquad 2xh'+h-x\rho=0,\qquad
 g(xp'-q)+Au(h+xp)=0
$$
with derivatives in $x$. These are polynomial, including the derivative factors. In degree $n>0$ the three new coefficients enter affinely because any product of two new terms starts in degree $2n$. The initial triple is $(1,0,1)$. In each of three prime fields the check solves the linear equations successively, verifying invertible pivots and the residual. It then forms the same 22 rows. The determinants modulo 1000003, 1000033, 1000037 are respectively 97533, 107977, 2364 ([output](rank.txt)). Nonzero pivots at each stage mean the rational jets used here reduce to these field elements. Even one nonzero residue certifies rank without having to resolve the determinant numerically.

A vanishing restriction must have all these coefficients zero. Thus the kernel has dimension at most one. The nonzero discriminant $\Delta=\prod_{i<j}(X_i-X_j)^2$ lies in it. This proves necessity of the asserted form even from one profile. Conversely $\Delta$ and its first derivatives vanish on the entire spherical slice. All responses computed within that slice, including the radial eigenproblem, are unchanged.

## 3. Exact acoustic range

Write $L=b+c(u+v)+duv$ and $t=\cos^2\theta$ for propagation angle to the radius. For $F_0$ the two-dimensional acoustic block in inertia-normalized coordinates is
$$
 I-(c+dv)ll^{\mathsf T},\qquad
 l=(\sqrt{v(1-t)/A},-\sqrt{ut/L})^{\mathsf T}.
$$
The remaining squared speed is affine between $(b+cu)/L$ at $t=0$ and $(b+cv)/L$ at $t=1$. These identities follow by inserting $F_1=A,F_2=L,F_{11}=F_{22}=0,F_{12}=c+dv,F_{23}=c+du$ and the divided difference $(F_1-F_2)/(u-v)=-(c+dv)$ in the normalized acoustic tensor. The block has one unit eigenvalue and its other eigenvalue interpolates between $(b+cv)/A$ and $(b+cv)/L$. All three nontrivial endpoints are strictly positive and at most one by the checks below.

At $(u,v,v)$ the only changed second derivatives are $F_{22},F_{33}$ by $+2\lambda(u-v)^4$ and $F_{23}=F_{32}$ by $-2\lambda(u-v)^4$. The block's second diagonal and the scalar both change by
$$
                   4\lambda v(u-v)^4(1-t)/L.
$$
At $t=0$ the second diagonal was one. Thus any positive $\lambda$ fails at the surface. For $\lambda<0$ the upper constraints can only improve. For the lower constraints it suffices to compare the smallest of the three positive endpoints with $4|\lambda| v(u-v)^4/L$ by the quadratic-form bound on the change.

Up to $x=39/32$ the certificate verifies this sufficient condition strictly even at $|\lambda|=0.00004910338$. On the remaining interval $u<v$, $u$ decreases and $v$ increases. The smallest endpoint is $(b+cu)/L$ since
$$
 (b+cv)L-(b+cu)A=(v-u)v(c^2-bd)>0.
$$
The ratio $(b+cu)/(4v(v-u)^4)$ decreases and takes its minimum at the surface. The sufficient condition is sharp there, as the scalar at $t=0$ becomes negative whenever $\lambda<-\ell_*$. Thus every intermediate parameter works and the two endpoints have different failure mechanisms.

**Extension test for other degree-six laws.** Given the energy on the full spherical slice, any two symmetric polynomial extensions differ by a constant multiple of $\Delta$. Indeed each pairwise difference divides the difference polynomial twice by exchange symmetry, and their squared product has degree six. For any extension with positive inertias, let $a_i,b_i$ be the first and second diagonal entries at $t=i$, and let the off-diagonal be $k_0\sqrt{t(1-t)}$. In addition to all scalar and diagonal endpoints being in $[0,1]$, the exact tests are
$$
 |k_0|\le\sqrt{a_0 b_1}+\sqrt{a_1 b_0},\qquad
 |k_0|\le\sqrt{(1-a_0)(1-b_1)}+\sqrt{(1-a_1)(1-b_0)}.
$$
Divide each determinant inequality by $t(1-t)$ and minimize in $t/(1-t)>0$, allowing limits. Both the block and the scalar are affine in the unknown coefficient of $\Delta$. Consequently its feasible set is an intersection of closed intervals over radii. If there is an anisotropic state, at least one nonempty interval is bounded unless that state already rules out all choices. By compactness and the interval property, infeasibility is witnessed by at most two radii. In the isotropic-only case the parameter is irrelevant. This test does not require rank 22. The rank computation is needed to pass from the whole spherical slice to just one observed star.

## 4. Validation and reproducibility

Run `python3 verify.py` with python-flint 0.8.0 and assertions enabled in this directory. The proof uses outward-rounded Arb balls, including for power-series coefficients, matrix solves and the determinant. Floating conversions in progress messages do not enter any inequality. See [enclosure.txt](enclosure.txt).

*Centre.* Use $k=24$, $X=1/64$. For a polynomial $Y$ of degree $k-1$, start with $y_0$ and solve successively
$$
 (nI-f_y(0,y_0))Y_n=[x^n] f(x,Y_{<n}),\qquad 1\le n<k.
$$
All solves enclose a unique solution. The formal coefficients used for the rank test are computed by composition with this polynomial. To justify them, set $y=Y+x^k Z$. Put $R_0=(f(x,Y)-xY')/x^k$ with its continuous extension. Its componentwise absolute bounds are given by the coefficients of $s^k$ in $f(x+s,Y(x+s))$ over $0\le x\le X$, by Taylor's theorem. The lower terms cancel exactly by construction. Write $G(x,Z)=(f(x,Y+x^kZ)-f(x,Y))/x^k$, extended by differentiation at zero. If $L_{ij}$ bound $|\partial_j f_i|$ in the tube $Y([0,X])+[-\beta,\beta]X^k$, the program verifies
$$
 \sup |R_{0,i}|+\sum_j L_{ij}\beta_j<k\beta_i.
$$
Hence $Z\mapsto\int_0^1 t^{k-1}(R_0(tx)+G(tx,Z(tx)))dt$ maps the closed continuous-function box into itself and contracts in the weighted sup norm. The fixed point solves the ODE by differentiation of the integral for positive $x$. The $O(x^k)$ remainder suffices for the rank proof. All divisions and the positive square root are regular on the tube.

*Outer steps.* At each exact dyadic interval $[x,x+h]$ compute a tube $B_*$ with $y(x)+[0,h] f([x,x+h],B_*)/[x,x+h]$ strictly inside it. The domain checks and the first-exit argument give existence throughout. Formal substitution into $y'=f/x$ gives the Taylor coefficients at the left endpoint through order $k-1$. The same recurrence at the full interval and tube encloses the order-$k$ Taylor coefficient at every intermediate point, providing the componentwise Lagrange remainder. Horner evaluation at $h$ advances the solution. Evaluation on $[0,h]$ encloses its full range for the physical tests. The late-interval derivative signs use
$$
 x u'=(f_1+2(b+cv-u(c+dv))f_2)/A,\qquad xv'=f_2
$$
with one-based indexing. Early intervals have $p>0$ throughout. On the last part $p$ strictly decreases and endpoint signs isolate the first zero in
$$
 x_R\in 5671351948/2^{32} + (28,33)/2^{42}.
$$
The whole final enclosure is used for $h=m/r$, $W$, and $\ell_*$. Only the portion through $x_R$ is physical. The other sign tests cover even the very short extension past it. There is no inference from the sign of a sampled mode alone.

**Checks and scope.** One replay with 384 bits and order 24 used 179 outer intervals. Increasing to 480 bits and order 27, and changing the step ratio bound from $1/24$ to $1/36$, gave 243 intervals and the same certified inequalities. The separate numerical benchmark checker, run locally on $F_0$ twice, gave raw compactness values 0.3900357022091039 and 0.39003570220185546 at its two resolutions. Its reported value after allowance is 0.39003370220185546 (L3, 31.2248). It does not certify the continuum proof or the inverse theorem. This is a local result pending independent review.
