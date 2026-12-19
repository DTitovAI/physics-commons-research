# Exhaustion of the first four branch points in the reflecting ball

## Claim and scope

Let $A=-\Delta_N$ on the open unit ball in three dimensions and $B_g=A+igz$ with real $g>0$. In the entire closed half-plane
$$
                             \operatorname{Re}\lambda\le 37/2
$$
there are exactly four branch points, all at real spectral values. In the counting convention of [PC-90410](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90410) the orders, in increasing gradient, are $2,4,4,2$. Each participating signed azimuthal sector has an ordinary two-sheet opening. In the table, both coordinates have error less than $10^{-7}$ about the given centers.

| sector magnitude | gradient | spectral value | total order |
|---:|---:|---:|---:|
|0|5.62262239400526|2.59580215043868|2|
|1|11.98552186222163|9.05494441056401|4|
|2|20.05687854961989|18.33738542780021|4|
|0|23.79512501032004|16.70391873520038|2|

This is a **partial** solution. It exhausts the half-plane for all positive gradients, with no cutoff in the space of modes. The question at greater spectral heights remains open. The centers come from [Zhang and Cui, issue 3539](https://github.com/OpenRSI-Foundation/physics-commons/issues/3539), whose [proof, Sections 3–11](https://github.com/DelicateNorman/spherical-pore-branches/blob/fd2847295aa71b19f5a33cc00c81a3a7e55d6314/proof.md) already gives much narrower **local** boxes, order two only below real part 5, and stronger exclusions at nonreal values. We use their constrained determinant and energy decomposition. The contribution here is the **exclusion of every other branch point throughout the stated half-plane**. The check includes a new large-gradient bound using two real directions of one complex eigenfunction.

## 1. Azimuthal sectors and the complementary gap

Restrict to $e^{im\phi}$, working with the radial and polar amplitudes with the azimuthal factor removed. We can use $m\ge0$ since opposite signs give identical analytic families. In a real polar basis the amplitude operator is complex symmetric for the bilinear pairing without conjugation. Its Laplacian part includes the angular kinetic energy. For orthonormal angular harmonics the upward coupling of multiplication by $z$ is $a_\ell r$ and the downward one is its transpose, with
$$
       a_\ell=\sqrt{\frac{(\ell+1)^2-m^2}{(2\ell+1)(2\ell+3)}} .
$$
The formula follows from the associated Legendre recurrence. Reflection in $z$ followed by conjugation of the amplitude preserves the sector operator, giving the conjugate spectral symmetry.

Here are details of the elementary energy tests used from the proposal. In channel $\ell$, the form is $\int_0^1(r^2|u'|^2+\ell(\ell+1)|u|^2)dr$ with measure $r^2dr$ for the norm. For a bound $b$ take $P=r^\ell\sum_{j=0}^n p_j r^{2j}$, $p_0=1$, $p_j=-bp_{j-1}/(2j(2\ell+2j+1))$. The exact rational tests in [check.py](check.py) certify positivity of every Bernstein coefficient $\sum_{j\le i}p_j\binom{i}{j}/\binom{n}{j}$ for $(\ell,b,n)=(1,4,5),(2,11,5),(3,20,7),(1,20,5)$. The first three also have $P'(1)>0$. Since $(A_\ell-b)P=-bp_n r^{\ell+2n}>0$, substitution $u=P v$ and integration by parts give a nonnegative derivative integral and boundary term $P'(1)|u(1)|^2/P(1)$ in addition to $\int r^2(A_\ell P/P)|u|^2$. Use the last test with Dirichlet data only. The calculation extends by form density. Angular comparison extends 20 to all $\ell\ge3$.

Let $E$ consist of the orthonormal solid harmonics $\sqrt{2\ell+3}\,r^\ell Y_\ell^m$, $m\le\ell\le2$. In a low channel put $u=r^\ell v$. Orthogonality to the solid imposes zero mean for weight $r^{2\ell+2}$. The energy is $\int r^{2\ell+2}|v'|^2+\ell|v(1)|^2$. The derivative term alone gives at least 20 times the norm squared. Indeed the first positive radial Neumann eigenvalue in dimension $2\ell+3$ is bounded below by the three-dimensional degree-one Dirichlet value. Differentiating the radial equation for the first nonconstant mode makes $r^\ell v'$ a Dirichlet mode of degree $\ell+1$, so the last polynomial test applies. Consequently on $Q=1-EE^*$ the complementary form costs at least 20.

There are no eligible sectors beyond $m=2$. For $m=0,1,2$ the termwise lower lists of Neumann energies are respectively $(0,4,11,20,\ldots)$, $(4,11,20,\ldots)$, $(11,20,\ldots)$ with all later bounds 20. On an invariant space of generalized eigenvectors the real trace is the sum of energies of any orthonormal basis. Min-max therefore bounds the real part of a multiple eigenvalue from below by the average of the first two bounds. At a nonreal multiple eigenvalue use four dimensions, including the conjugate. We use the following conservative lower endpoints:
$$
          x_{\rm real}=(2,7,15),\qquad x_{\rm nonreal}=(8.75,13.75,17.75).
$$
These arguments are in the spirit of Sections 4–6 of the proposal. Coincidences between different sectors cannot create a branch from separate analytic curves.

## 2. A trap for a multiple point, independent of the gradient

For an algebraically multiple eigenvalue $\lambda=x+iy$ within a single sector choose a norm-one amplitude $\psi$ with
$$
                         \int \psi^2=0 . \tag{1}
$$
Here the integral is on the meridional space with its measure, or in real angular coefficient coordinates. If the eigenspace has dimension at least two, the complex quadratic form has a nonzero isotropic vector. Otherwise the eigenvector starts a Jordan chain. Moving $B_g-\lambda$ through the bilinear pairing gives (1). It follows that $\sqrt2\,\operatorname{Re}\psi$ and $\sqrt2\,\operatorname{Im}\psi$ are orthonormal real amplitudes. This use of the sector is essential for nonzero $m$.

The eigenvalue identity gives form energy $x$ and $\mu=y/g=\langle z\rangle_\psi$. Test the weak equation against $z\psi$. The imaginary part gives
$$
     g\|(z-\mu)\psi\|^2
        =\left|\operatorname{Im}\int\bar\psi\,\partial_z\psi\right|
        \le\sqrt x . \tag{2}
$$
The two-real-direction variational principle applied to the real self-adjoint operator $A+625(z-\mu)^2$ now implies
$$
 \frac{\lambda_1(A+625(z-\mu)^2)+\lambda_2(A+625(z-\mu)^2)}2
 \le x+625\sqrt x/g . \tag{3}
$$
The eigenvalues here are in the same fixed sector. Below we certify a uniform lower bound of $1778903/57600$ for the left side, strictly greater than $18.5+625\sqrt{18.5}/240$. Thus **$g<240$**. Also $|y|\le g$.

### Continuum lower bound for (3)

We spell out the compression because a plain Ritz computation would have the wrong bound direction. Let $P_d$ be projection onto polynomials of total degree at most $d$ in this sector, and $R=\mathbf r\cdot\nabla$. The form
$$
       \int (|\nabla f|^2-|Rf|^2)
$$
is nonnegative. Its operator on polynomials is $-\Delta+R^2+3R$ since the normal flux vanishes on the sphere. It preserves total degree and acts by $j(j+3)$ on $P_j-P_{j-1}$ by symmetry and the top-degree action. For general form-domain functions the same lower decomposition follows by projecting on any finite number of degrees, using integration by parts on polynomial test functions and nonnegativity on the remainder, then polynomial completeness. Polynomials in the sector are dense in sector $L^2$ by full polynomial density and azimuthal projection.

Take $d=12$. For the remaining positive term $\|Rf\|^2$, project the output onto polynomials of degree at most $d$ vanishing on the sphere. Pairing with such $v$ gives $\langle v,Rf\rangle=-\langle (R+3)v,f\rangle$, which sees only $P_df$. Also
$$
      \|(z-\mu)f\|^2\ge \|P_{d-1}(z-\mu)P_df\|^2
$$
since multiplication raises degree by at most one. Hence a lower form is block diagonal with tail bound $13\cdot16=208$ and a finite matrix
$$
        M(\mu)=A_0+625(X-\mu Y)^t(X-\mu Y), \tag{4}
$$
where $A_0$ is the weighted polynomial energy plus the projected radial term, $X=P_{d-1}zP_d$, $Y=P_{d-1}P_d$.

In [trap.py](trap.py) the radial monomials $r^{\ell+2i}$ have Gram entries $1/(2\ell+2i+2j+3)$. Write the Gram matrix as $H^tH$ using upper triangular $H$. In orthonormal coordinates $R$ acts by $H\operatorname{diag}(\ell+2i)H^{-1}$ and evaluation at 1 is the row $v=(1,\ldots,1)H^{-1}$. Therefore the added radial form in each channel is $R^t(I-v^tv/(vv^t))R$. For multiplication into the next channel the monomial index stays the same. Transform the full product to orthonormal coordinates in that channel **before** dropping rows, then use transposition for the reverse coupling.

At $\mu=j/24$, $0\le j\le24$, the checker proposes two rational shifts and numerical basis vectors. For the first shift it certifies strict positive diagonal dominance of the shifted form in the entire proposed basis, for the second on the columns except the first. This proves the bounds by min-max and also verifies the required independence. The shifts are below 200, so the tail bound suffices. The grid minima of their half-sums in the recorded run are $6231/200,7901/200,1017/20$. Between consecutive nodes (4) equals the linear interpolant minus a positive term bounded above by $625I/(4\cdot24^2)$. The sum of the two lowest eigenvalues is concave in the matrix by its variational definition. Reflection covers negative $\mu$. This proves the bound in (3) with the indicated subtraction. The continuous region is covered, with no assumption on eigenvalue variation between nodes.

## 3. Analytic determinant for the remaining region

Use the phased basis $i^{\ell-m}Y_\ell^m$ and denote the spectral parameter by $t$. Now $T=A+gZ-t$, where $Z$ is real skew, with upward entry $a_\ell r$ and negative transpose downward. For $J_{\ell\ell}=(-1)^{\ell-m}$, $JT$ is symmetric under ordinary transpose, and $\|Z\|\le1$. Take $E$ in these coordinates and $Q=1-EE^t$. When $\operatorname{Re}t<20$ and $g$ is real, the complementary form has inverse norm at most $1/(20-\operatorname{Re}t)$ on complementary $L^2$ data by Section 1. It is coercive in the form norm and remains invertible locally in both complex parameters.

Solve
$$
             TU=EF,\quad E^tU=I,\quad D=U^tJTU,\quad d=\det D.
$$
This amounts to solving the complementary form equation with the given moments. The remaining functional lies in the span of $E$, hence the resulting columns are in the operator domain. $D$ equals $F$ multiplied on the left by the signature on $E$. A kernel of $T$ must have a nonzero moment and the elimination is exact. As in Sections 7–8 of the proposal, $D_t=-U^tJU$, $D_g=U^tJZU$, since variations of the columns lie in $Q$. To check algebraic multiplicity, $T^{-1}$ differs from the analytic complementary solution operator by $UD^{-1}U^tJ$. Integrate $-T^{-1}$ on a small spectral circle and take the trace after removing the analytic term. Cyclicity gives the integral of $d_t/d$ with the same normalization. A sector multiple point therefore satisfies $d=d_t=0$.

The [box certificate](enclosures.md) excludes this system over the remaining real and complex parameters except in four disjoint neighborhoods. Each contains a unique solution, real, with $d_gd_{tt}\ne0$. Solving for $g$ as an analytic function of $t$ gives a quadratic critical point with nonzero quadratic coefficient. Local inversion gives two exchanged sheets. The neighborhoods in the table do not overlap, and there are no additional branching sectors there beyond reflection. Multiplying the nonzero sectors by two gives the claimed orders. Analytic spectator sheets have no effect on this count.
