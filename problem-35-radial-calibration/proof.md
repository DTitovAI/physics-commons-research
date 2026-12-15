# A sharp radial two-electron Lieb–Oxford inequality by calibration

Denis Titov (Independent researcher), with OpenAI Codex. Computer-assisted proof for review.

## 1. Claim and reduction

For a symmetric probability law on two points in three dimensions let the sum of its marginals have density $\rho$, of mass 2, with $\rho\in L^{4/3}$. Write $D=\frac12\iint \rho(x)\rho(y)/|x-y|$ and $E$ for the mean inverse distance between the points. Infinite $E$ is harmless for an upper bound. Put $I=\int \rho^{4/3}$.

**Theorem.** For densities radial about a fixed center, the supremum of $(D-E)/I$ is attained. It is

$$
 L=(4\pi/3)^{1/3}u^4,\qquad
 1.2565571895916<L<1.2565571895919,
$$

where the parameter $u$ is specified by the two endpoint equations and small box in Sections 2 and 5. The optimal radial density is unique up to dilation. There is no assumption on the angular or radial coupling in this upper bound. The result gives an explicit lower bound for the unrestricted two-particle constant. Whether an unrestricted optimizer is radial is left open. The continuous optimizer need not belong to a finite polygonal submission format.

Use the increasing mass quantile $R(t)$ for the radius, $0<t<2$. The radial mass law has density $4\pi R^2\rho(R)$ with respect to radius and total mass 2. For a fixed radial density the best interaction pairs opposite directions with reversed mass ordering. Indeed the distance is at most the sum of the radii. The mixed derivative of $1/(r+s+\epsilon)$ is positive, so the minimum pairs the quantiles in reverse order. To see this, integrate the mixed derivative over $[0,r]\times[0,s]$ and average. The joint upper-tail probability is bounded below by the positive part of the sum of the two tail probabilities minus one, attained simultaneously by that ordering. The remaining terms use only the marginals. Let $\epsilon$ decrease to zero. Uniform angular rotation realizes the bound. Newton's shell formula gives the first term in

$$
 D-E \ \le\ \int_0^2 \frac{t}{R(t)}\,dt -
 \int_0^1\frac{dt}{R(t)+R(2-t)}.
$$

The first integral is finite, for instance by Hölder on balls near zero, giving $t=o(R(t)^{3/4})$ if $R(0+)=0$.

On $0<t<1$ write $x=1/R(t)$, $y=1/R(2-t)$, $z=y/(x+y)$. Then $0<z\le1/2$, $x$ decreases and $y$ increases. Put $m=-x'$, $n=y'$ for the ordinary a.e. derivatives. Thus

$$
 D-E \le \int_0^1 N\,dt,\quad
 N=tx+(2-t)y-\frac{xy}{x+y},\qquad
 I=(4\pi)^{-1/3}\int_0^1(x^{4/3}m^{-1/3}+y^{4/3}n^{-1/3})\,dt .
$$

Indeed mass substitution gives $R'=1/(4\pi R^2\rho(R))$ a.e. The mass law assigns zero mass to exceptions to differentiability of the absolutely continuous cumulative function and to its zero or infinite derivatives. The inverse derivative identity at the remaining points follows by taking difference quotients. The variables may also have singular variation, dealt with in Section 3.

## 2. The central path

Put $\ell=L/(4\pi)^{1/3}$ and $c=4(\ell/3)^{3/4}=4u^3/3$. Solve for $A,B>0$ and $0<r\le1/2$ by

$$
 A'=c A^{1/4}-t+r^2,\quad
 B'=2-t-(1-r)^2-cB^{1/4},\quad
 tr'=r(1-r)(U+V),\qquad
 U=\tfrac c4 t A^{-3/4},\quad V=\tfrac c4 t B^{-3/4}.
$$

Use $s=t^{1/12}$, $A=s^{16}a$, $B=s^{12}b$, $p=s^4d$, $r=p/(1+p)$. The regular branch at $s=0$ has $(a,b,d)=(u^4,1,D_0)$. At $s=1$ require $a=b$ and $d=1$. In the code the shooting parameter $D_0$ is named D. These conditions give $r(1)=1/2$, and the equation for $r$ gives strict increase. Sections 4–6 certify existence and all signs used below.

Why use this system? For any positive cost multiplier $P$,

$$
 \min_{m>0} \{\ell x^{4/3}m^{-1/3}+Pm\}=cx P^{1/4},
 \quad m/x=(c/4)P^{-3/4}.
$$

With the linear potential $Ax-By$, minimizing over both speeds leaves, after division by $x+y$, exactly $-(z-r)^2$. A first-order calibration therefore fails. We correct the potential at second order without changing the central path.

## 3. Global comparison and equality

Set $X=s^3$. Use a tensor Bernstein polynomial $K=K(X,2z)$ of degrees 4 and 3 on the unit square. The row index increases with the first argument. The coefficients, multiplied by 1000, are
~~~
1986 2500 1678 1259
 200 2500 1727 1241
1156 2500 2500 1759
 604 1088  200  200
 786 1005 1376 2488
~~~
Subscripts $z$ below include the factor 2. Write $\dot K=t\partial_t K$ at fixed $z$, so $\dot K=X K_X/4$. Define

$$
 \Phi=Ax-By-t(x+y)K(z-r)^2,\qquad
 f=(r+z)K+z(z-r)K_z,\quad
 g=(2-r-z)K+(1-z)(z-r)K_z.
$$

Then $P=\Phi_x=A+t(z-r)f$, $Q=-\Phi_y=B+t(z-r)g$. Both are strictly positive by Section 6. Denote $\alpha=A/t=s^4 a,\ \beta=B/t=b$ and

$$
 H(v)=\frac{q^2+2q+3}{(q+1)^2(q^2+1)^2},\qquad q=(1+v)^{1/4}.
$$

The identity $4(q-1)=v-v^2 H(v)$ is exact. Substitution and collection of terms give

$$
 \frac{c x P^{1/4}+c y Q^{1/4}-N-\partial_t\Phi}{x+y}
  =(z-r)^2 J,
$$

where

$$
\begin{aligned}
J={}&K+\dot K-1
 + U[(1-z-2r)K+z(1-z)K_z]
 + V[(2-z-2r)K+z(1-z)K_z]\\
 &-(1-z)U\,\frac{f^2}{\alpha} H((z-r)f/\alpha)
 -z V\,\frac{g^2}{\beta} H((z-r)g/\beta).
\end{aligned}
$$

For example, the terms linear in the change of the two fourth roots give $(z-r)[(1-z)Uf+zVg]$. The time derivative contributes $-2K(z-r)r(1-r)(U+V)$ in addition to $(K+\dot K)(z-r)^2$. These terms produce the two brackets above. Section 6 certifies $J>1/100$ throughout.

The speed minimization now bounds the ordinary derivative of $\Phi$ from above by $\ell(x^{4/3}m^{-1/3}+y^{4/3}n^{-1/3})-N$. Its singular part is nonpositive. On each interior compact interval this follows from the chain rule for functions of bounded variation, since the two partial derivatives have strict opposite signs and a jump decreases $x$ and increases $y$. At $t=1$ the left limit is nonnegative, with equality only for $x=y$, by monotonicity and $A(1)=B(1)$. At 0 the limit is 0. Indeed $t^{4/3}x\to0$, $y$ is bounded, $r=O(t^{1/3})$ and $(x+y)z^2\le y$. Integrating and taking limits proves $D-E\le L I$.

For attainment take $x(1)=y(1)=1$, $x'/x=-U/t$, $y'/y=V/t$. The ratio has $y/x=p$ by the differential equation and terminal value. Near zero $U=1/3+O(s^4)$, $V=O(s^3)$, so $x\sim C t^{-1/3}$, $y$ tends to a positive constant and both cost integrals converge. These smooth strictly monotone branches define an absolutely continuous radial mass distribution via $R(t)=1/x(t)$ and $R(2-t)=1/y(t)$. The inverse is absolutely continuous locally on each open branch and loses no mass at their endpoints. Opposite directions, a uniform orientation and uniform $0<t<1$ followed by random interchange of the two particles attain equality. Conversely, equality excludes any singular change on an interior compact interval or any median gap. It forces $z=r$ a.e. and both minimizing speeds. This determines the quantile up to a common scale.

**Shape near the center.** The optimizer rises initially. In fact the system gives
$a=u^4+(3/4)D_0^2s^4+o(s^4)$, hence $U=1/3-(3D_0^2/(16u^4))s^4+o(s^4)$.
Integrating $d\log R/d\log s=12U$ on the inner branch yields
$R=C_0 s^4(1-(9D_0^2/(16u^4))s^4+o(s^4))$ for some $C_0>0$. Since
$\rho(R)=t/(4\pi R^3U)$, the density divided by its central limit is
$1+(9D_0^2/(4u^4))s^4+o(s^4)$. These expansions are analytic in $s$ near zero after removal of the displayed leading power. In particular the maximizer cannot be nonincreasing.

## 4. Singular endpoint and starting data

The following details specify the proof by ball arithmetic. In the $s$ variable the equations, with a subscript for differentiation, become

$$
\begin{aligned}
 s a_s&=12ca^{1/4}-16a+12s^4((d/(1+s^4d))^2-s^4),\\
 s b_s&=12(2-s^{12}-(1+s^4d)^{-2}-cs^3b^{1/4}-b),\\
 s d_s&=d(3c(a^{-3/4}+s^3b^{-3/4})-4).
\end{aligned}
$$

Take complex parameters within 0.01 of the center values in Section 5. Normalize $a=u^4(1+\xi)$, $b=1+\eta$, $d=D_0(1+\omega)$. Use the Banach algebra norm $\|v\|=\sum |v_j|4^{-j}$ of power series in $s$. Take orders at least $(4,3,3)$ and radii $(.001,.05,.05)$ for $(\xi,\eta,\omega)$. Divide each norm by its respective radius and take the maximum as metric. Write $g=(1+s^4d)^{-1}$. A fixed point map is given by applying $(s\partial_s+12)^{-1}$ to the first two expressions below and $(s\partial_s)^{-1}$ to the last:

$$
\begin{aligned}
 &16((1+\xi)^{1/4}-1-\xi/4)+12u^{-4}s^4((dg)^2-s^4),\\
 &12(1-s^{12}-g^2-cs^3(1+\eta)^{1/4}),\\
 &(1+\omega)[4((1+\xi)^{-3/4}-1)+3cs^3(1+\eta)^{-3/4}].
\end{aligned}
$$

The inverses divide coefficients by $j+12$ or $j$. The map preserves the stated orders. Here are explicit contraction checks. Use $12/|u|^4<17$, $|c|<1.15$, $|D_0|<.156$, $\|d\|<.164$, $\|g\|<1.001$, $\|1-g^2\|<.0014$. On the given balls, the binomial series for the nonlinear remainder in the first line has norm at most $.001^2$ and derivative norm below .001. The fourth root on the second line has norm below 1.014 and derivative norm below .27. The two negative powers on the third line have derivative norms below .76 and .84 respectively and the second has norm below 1.041. These follow by summing absolute binomial series or their derivatives at the stated radii.

Thus the image norms are less than $(.00014,.021,.022)$. For clarity, row bounds on the Lipschitz constants in the normalized metric are

$$
\begin{aligned}
 &.001+\frac{17}{16\cdot256}\,2(.164)(1.001)^3(.156)\frac{.05}{.001},\\
 &2(1.001)^3(.156)/256+1.15(.27)/64,\\
 &\big[4(.76)(.001)+3(1.15)(1.041)/64+
 1.05(4(.76)(.001)/.05+3(1.15)(.84)/64)\big]/3.
\end{aligned}
$$

Each is below .1. Consequently the normalized solution exists and is analytic in the parameters by uniform convergence of the iterates. The triangular coefficient calculation in function start computes degrees 0 through 110, inserting the current coefficient of $\xi$ before solving for the coefficient of $\omega$. At $s=1/8$ the normalized tails have absolute value below $2^{-110}$. The starting values of $a,b,d$ have modulus below 2 throughout the complex parameter domain. Cauchy's inequality on radius .005 therefore bounds all their second parameter derivatives by 160000 near the real shooting box. Function init uses forward differences of step $10^{-15}$ at the center, with inflation $160000(2h+10^{-15})$ for parameter half-width $h$. This includes the truncation error and the variation over the whole box.

## 5. Verified shooting

Set

$$
 (u_*,D_*)=(.9396256147808956,.144540324686916),\qquad h=10^{-14}.
$$

Take the real closed square of half-width $h$ there. Append $u_s=0$ to the system and write $Y=(a,b,d,u)$, $Y_s=F(s,Y)$. Function field evaluates $F$ or its explicit Jacobian $F_Y$ at fixed $s$. For the endpoint residual $G=(a(1)-b(1),d(1)-1)$ use

$$
 C=10^{-3}\begin{pmatrix}195&0\\-183&256\end{pmatrix}.
$$

The ball checks in shoot give $\|CG_*\|_\infty<h/4$ and $\|I-CG'\|_\infty<1/2$ throughout the square. The map $v\mapsto v-CG(v)$ therefore contracts the square into itself. The resulting zero gives the asserted interval for $L$ by monotonicity. Only existence of one zero is needed for the calibration.

Here is how the inclusions used in that test are obtained. With Python and python-flint, verify.py uses Arb real balls and truncated series. The midpoint solution enclosure and the derivative enclosure with respect to both parameters are propagated separately. At each time the starting box is the center enclosure enlarged by the derivative row sums times $h$. For trial step length $l$ and time interval $T$, enclosure requires a positive box $Z$ containing the starting box plus every increment in $[0,l]F(T,Z)$ strictly in the varied coordinates. The fourth coordinate is constant. The usual first-exit argument and local existence apply. It also checks $l\sup\|F_Y\|_\infty<1/2$, so the local flow Jacobian has norm at most $e^{1/2}<2$.

Function coeff computes Taylor coefficients of the flow from the differential equation by dividing the coefficient of order $j$ on the right by $j+1$. For the local flow Jacobian, jac starts at the identity and applies the corresponding recurrence to $W'=F_Y W$. The derivative enclosure uses terms through degree 3 and the degree-4 Taylor remainder. The fourth coefficient starting at any intermediate time is evaluated on $T,Z$ and multiplied on the right by an enclosure of the transition to that time, entrywise $[-2,2]$. This follows by composing local flows, or by the variational equation. The center trajectory is recentered at each step. Its point Taylor series uses degrees 0 through 17 and the coefficient of degree 18 over $T,Z$ as a remainder bound. The derivative of the local flow bounds the change from the midpoint to the full center enclosure. It also propagates the two columns of parameter derivatives by matrix multiplication. All Taylor remainders may be taken componentwise. The initial step proposal is $1/256$ or the remaining length. Failed enclosures are discarded and the step halved. The checks must reach $s=1$.

## 6. Global sign certificate

Function angular evaluates $J$ and the two signs by inclusion on each accepted box, subdividing the angular interval $[0,1/2]$ into closed subintervals as needed. The Bernstein evaluations use finite differences or the equivalent cubic polynomial. The variables in the code are aa for $a$, a for $\alpha$, b for $\beta$. Positivity is checked in the form $1+(z-r)f/\alpha>0$, $1+(z-r)g/\beta>0$. When $v=(z-r)f/\alpha>1$ and $f>0$, the first loss is also enclosed via the exact expression

$$
 (f^2/\alpha)H(v)=\frac{f}{z-r}\left(1-\frac4{(1+q)(1+q^2)}\right).
$$


For the entire starting interval $0<s\le1/8$ the bounds in Section 4 suffice. Write $m_0=d/(1+s^4d)$, so $r=s^4m_0$. In the first region $z\le20r$, use $0\le z\le1/1024$ and $w=z/s^4\in[0,20m_0]$. Substitute $f=s^4[(w+m_0)K+z(w-m_0)K_z]$ directly. In the second region $z\ge20r$, the code checks $K>0$ and $K+zK_z>0$. Hence $f=(z-r)(K+zK_z)+2rK>0$ and

$$
 (f^2/\alpha)H(v)\le f/(z-r)\le(1+2/19)K+zK_z .
$$

These two tests have no singular division at zero. For the rest of the interval a failure to certify angular positivity triggers a shorter time step. The code proceeds only after strictly proving the displayed signs and $J>1/100$ on every covering box. Exploratory floating point calculations are not inputs to these tests apart from the displayed constants.

## 7. Scope and sources

The radial coupling, the density optimization viewpoint and the search for good trial profiles have precedents in [Seidl, Vuckovic and Gori-Giorgi](https://arxiv.org/abs/1508.01715) and [Seidl, Benyahia, Kooi and Gori-Giorgi](https://arxiv.org/abs/2202.10800). [Di Marino and Lelotte](https://arxiv.org/abs/2607.11440) address compact support, and [Rosenzweig](https://arxiv.org/abs/2608.17155) addresses existence and strict growth for fixed particle number. Here the proposed contribution is a sharp inequality and equality characterization in the two-particle radial density class. There is a strict comparison away from the central ratio of inverse radii. No symmetry reduction of the unrestricted density optimization is asserted. No upper bound for three or more particles follows from this argument.
