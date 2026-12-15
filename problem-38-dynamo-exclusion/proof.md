# A trace and rotation obstruction to spherical dynamos

Denis Titov · Independent researcher · [OpenPhysics-Bench Problem 38](https://openrsi.foundation/openrsi-physics/#task-spherical-dynamo-onset)

**Theorem.** In the unit ball with diffusivity one, let $u$ be a real divergence-free no-slip velocity in $H^1_0$. Put $R=\|\operatorname{curl}u\|_2$ in root-mean-square units. For a nonzero solenoidal magnetic mode satisfying the pseudo-vacuum condition,
$$
 \gamma B+\operatorname{curl}\operatorname{curl}B
       =\operatorname{curl}(u\times B),\qquad n\times B=0,
 \qquad \Re\gamma\ge0,
$$
one must have **$R>5.30$**. The mode may be complex and the velocity need not have any symmetry. Moreover, magnetic energy decays exponentially for $R\le4.61$, even if the velocity varies in time and obeys this bound almost everywhere. The second assertion concerns finite-energy solutions satisfying the energy inequality.

Here and below $V=4\pi/3$. All norms and inner products on the ball use measure $dx/V$, except where explicitly stated. Absorbing the factor $Rm$ into velocity in Luo et al. (2020), equations (2.2)–(2.4), gives precisely $R=Rm$. This is a necessary condition for the continuous problem. The theorem supplies no low-threshold flow and makes no assertion about spurious eigenvalues in finite truncations.

## 1. The energy bound including the wall

Use $B\in H_0(\operatorname{curl})$ with distributional divergence zero. The equation is understood weakly, pairing the two outer curls against the curl of a test in $H_0(\operatorname{curl})$. On the smooth ball this field belongs to $H^1$ by the Maxwell regularity estimate. Set $y=\|B\|_2$, $X=\|\operatorname{curl}B\|_2$ and $T=V^{-1}\int_{\partial} |B|^2$. Then
$$
 X^2=\|\nabla B\|_2^2+2T,\qquad \|\nabla u\|_2=R.
$$
Indeed, integrating $|\operatorname{curl}B|^2+|\operatorname{div}B|^2-|\nabla B|^2$ leaves the boundary term $B_n(\operatorname{div}B-\partial_n B_n)$ for a real normal field. This is $2 B_n^2$ on the unit sphere. Extend the identity by $H^1$ approximation with zero tangential trace, and sum over real and imaginary parts. For $u$ the boundary term vanishes.

First take a real field, write $f=|B|$, $b=B/f$ where $f>0$, and put
$$
 A=\|\nabla f\|_2^2+T/2,\qquad
 D=V^{-1}\int_{f>0} f^2|\nabla b|^2,\qquad
 A+D=X^2-\tfrac32 T=:Z .
$$
The decomposition is pointwise almost everywhere by the chain rule away from zeros. Weak gradients vanish almost everywhere on each constant level set.

Use the whole-space sharp Sobolev constant $C=(2/\pi)^{2/3}/\sqrt3$, with ordinary Lebesgue integrals on $\mathbb R^3$. Extension by zero for $u$, and Kelvin extension $r^{-1} f(x/r^2)$ outside the unit ball for $f$, give
$$
 \|u\|_6\le V^{1/3} C R,\qquad \|f\|_6\le V^{1/3}s\sqrt A,\qquad s=2^{1/3}C .
$$
Indeed inversion doubles the sixth-power integral. In the exterior Dirichlet integral substitute $t=1/r$. The radial term becomes $(f+t\partial_t f)^2=t^2(\partial_t f)^2+\partial_t(tf^2)$, while the angular contribution repeats the interior one. Thus the whole Dirichlet integral is $2VA$. Approximation gives the inequality in $H^1$. For a vector velocity or a complex field take the scalar norm and use the gradient inequality for its modulus.

The production $F=\langle\operatorname{curl}B,u\times B\rangle$ for a real field is $\langle B,(B\cdot\nabla)u\rangle$. The traceless tensor $b\otimes b-I/3$ has norm $\sqrt{2/3}$, while the strain has RMS norm $R/\sqrt2$ by incompressibility and no slip. Hence
$$
 |F|\le R\|f\|_4^2/\sqrt3
     \le\sqrt{V/3}\,R s^{3/2} y^{1/2} A^{3/4}.
$$
The same integral after moving the derivative is $-\langle u,(B\cdot\nabla)B\rangle$. Since $b\cdot\nabla f=-f\operatorname{div}b$ we have
$$
 |(B\cdot\nabla)B|= f^2 |(b\cdot\nabla)b-b\operatorname{div}b|
       \le\sqrt2 f^2|\nabla b|.
$$
In coordinates with $b=e_3$ the third row of $\nabla b$ vanishes. The third column and the trace of the transverse block use disjoint entries. Hölder with exponents $6,3,2$ on $u,f,f|\nabla b|$ gives
$$
 |F|\le \sqrt{2V}\,C R s^{1/2} y^{1/2} A^{1/4}D^{1/2}.
$$
The two bounds cross at $A/Z=(1+2^{2/3}/6)^{-1}>1/3$. The first increases up to that point, the second decreases thereafter. Therefore
$$
 |F|\le K R y^{1/2} Z^{3/4},\qquad
 K^4=\frac{1024}{2187\pi^2(1+2^{2/3}/6)^3}<0.02346 . \tag{1}
$$
For complex fields this holds for the absolute value of the **real part** of production, by applying the estimate to both parts and using Hölder on their sum. The scalar bound for $f=|B|$ with $A\le X^2$ still holds.

Normalize $y=1$. Taking the real part in the mode equation gives $X^2\le K R Z^{3/4}$. We have $X>0$ by the spectral gap below. Raising to the fourth power and using $(1-t)^{-3}\ge1+3t$ gives the necessary condition
$$
 X^2+\tfrac92 T\le X^2(1-3T/(2X^2))^{-3}\le K^4R^4 . \tag{2}
$$
For the **complex** production itself Hölder instead gives
$$
 |\gamma+X^2|\le X\|u\|_6\|B\|_3
   \le J R X^{3/2},\qquad J=\sqrt V C\sqrt{s}<0.642. \tag{3}
$$
In particular for $R\le5.30$, (2) implies $X^2<p=18.52$ and (3) gives $|\Im\gamma|<25$. Indeed $0.642^2(5.30)^2 t^{3/2}-t^2$ increases up to $p$ and takes a value below $625$ there.

## 2. Orthogonal sectors and two trace penalties

Use the electric Maxwell modes on the ball, as in [Lamberti and Zaccaron, §6](https://arxiv.org/abs/2004.11316). Here are the details of the normalization. For real spherical harmonics $Y$ of degree $l\ge1$ with $\int_{S^2}Y^2/V=1$, put $L=l(l+1)$, $U=n\times\nabla_S Y$, $\psi_l(x)=xj_l(x)$ with $j_l$ the spherical Bessel function. The sectors are

* toroidal, $j_l(kr)U$ at a positive zero of $\psi_l$,
* poloidal, $\operatorname{curl}(j_l(kr)U)$ at a positive zero of $\psi_l'$.

Use orthonormal versions. The curl energy of a unit mode is $k^2$. To see completeness, decompose at each radius into radial, tangential gradient and tangential rotated-gradient harmonics. Divergence zero links the first two coefficients, giving the curl representation in the second family. The degree zero solenoidal radial field $c/r^2$ is excluded. For either family the scalar radial problem on $v=rj_l(kr)$ is
$$
 -v''+Lr^{-2}v=k^2v
$$
with regularity at zero and respectively Dirichlet or Neumann data at 1. For poloidal fields the squared norm of the curl representation is $L\int_0^1(|v'|^2+L|v/r|^2)\,dr$, so completeness there uses the Neumann form norm. The energy decomposes as $\sum_i k_i^2|B_i|^2$ by the same radial expansion (the poloidal tangential boundary condition is $v'(1)=0$). Curls divided by $k_i$ of the orthonormal modes are orthonormal as well.

We use the following rational brackets.
* The first poloidal dipole has $2.7437<k<2.744$. The first poloidal quadrupole has $3.87<k<3.88$. In either family of poloidal modes with these degrees all higher radial roots are above 6.
* Toroidal roots exceed $4.49$ for $l=1$ and $5.75$ for $l=2$. All roots exceed $4.90$ at degree 3. For $l\ge4$ use $k^2\ge l(l+1)+8.97$.

For verification, Dirichlet roots of radial indices one and two exceed $\pi$ and $2\pi$ by comparison with the interval without the positive potential. Positivity of $\psi_1(4.49)$ and $\psi_2(5.75)$ thus brackets the first zeros from below. Before its first zero $\psi_l$ is positive and its second derivative changes from positive to negative at $\sqrt L$. Hence a positive derivative at a trial point before this first zero places it below the first Neumann root. The sign checks in [bounds.py](bounds.py) give the stated brackets, using Dirichlet monotonicity also for degree 3. For $l=1$, $\psi_1'(6)<0$ and $6<2\pi$ place 6 before the second Neumann root by interlacing. The radial min-max principle gives monotonicity in $L$ for each boundary condition, and even an increase of at least the change in $L$ since $r^{-2}\ge1$. This proves the last bound by comparison to the degree 2 Neumann problem.

Let $H=\nabla(r^lY)/\sqrt l$ be a unit solid harmonic gradient. Integration by parts and orthogonality give
$$
 T\ge\sum_{l,Y} l|\langle H,B\rangle|^2 .
$$
Only the corresponding poloidal sector contributes to each coefficient. The squared overlap of the first poloidal mode there with $H$ is
$$
 m_l^2=\frac{2(l+1)}{k^2-L}. \tag{4}
$$
In fact the unnormalized mode has radial boundary coefficient of magnitude $L|j_l(k)|$. Its norm squared is $L k^2\int_0^1r^2j_l(kr)^2\,dr=L(k^2-L)j_l(k)^2/2$. For the integral, use $\psi''=(L/x^2-1)\psi$ to verify
$$
 \frac d{dx}\big[x(\psi')^2-\psi\psi'+(x-L/x)\psi^2\big]=2\psi^2
$$
and use $\psi'(k)=0$. This yields (4). In particular $m_1^2>0.72$, $m_2^2>0.66$.

In a fixed sector let $a$ be the first coefficient, $h$ the remaining vector of coefficients, and take $t<36$. In $X^2+4.5 T-t y^2$, the higher modes and this trace penalty together contribute at least
$$
 (36-t)\|h\|^2+4.5l\,|m_l a+\langle H,h\rangle|^2
 \ \ge\ \frac{4.5 l\,m_l^2 |a|^2}{1+4.5 l(1-m_l^2)/(36-t)} .
$$
Choose signs on the modes to make $m_l$ positive. The last estimate is completion of the square since the high projection of $H$ has squared norm at most $1-m_l^2$. Add $(k^2-t)|a|^2$. Taking $t=10.60$ in degree 1 and $t=19.95$ in degree 2 proves
$$
 X^2+4.5 T\ge10.60\, y^2,\qquad
 X^2+4.5 T\ge19.95\, y^2 \quad\text{on the poloidal quadrupoles}. \tag{5}
$$
The first inequality uses the other sectors' free energy gaps too. Under $R\le4.61$, (1)–(2) and (5) give $\Re F\le [K^4(4.61)^4/10.60]^{1/4} X^2$ with bracket strictly less than one, by rescaling. The energy inequality and $X^2\ge7.52\, y^2$ prove the uniform exponential decay assertion.

The [rotation test](rotation.md) completes the proof for modes up to $5.30$. A [separate finite hierarchy](hierarchy.md) describes how to test larger exclusions for stationary growth.
