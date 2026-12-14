# Convergence of the undamped spherical mass iteration

## Theorem S

Let $a,M>0$, $R=M/a$, $L=|x\times v|^2$. Take
$$\Phi(E,L)=(-a-E)_+^k L^\ell,\qquad
k,\ell\ge0,\qquad n=k+\ell+3/2<5.$$
An irrelevant angular factor for $\ell=0$ is one. Put $q=1+1/n$, $w(r)=r^{2\ell/(n+1)}$ (one if $\ell=0$). Start with **any** nonnegative radial $\rho$ supported in the closed 3-ball of radius $R$, with mass $M$ and $\rho/w\in L^q$. At every step compute the Newtonian potential, integrate the given profile over velocities, and multiply the resulting spatial density by $M$ divided by its integral. Then the iterates converge in the norm $\|\rho/w\|_q$ and in $L^1$ to the unique fixed point in this class. No relaxation parameter, radial monotonicity or neighborhood of the fixed point is required.

The assertion of interest here is convergence of the specified iteration. Classical equilibrium theory already gives spherical examples. See [Rein](https://arxiv.org/abs/math-ph/9810013), [Andréasson–Kunze–Rein](https://arxiv.org/abs/2412.01544), and [Hernandez, #601](https://github.com/OpenRSI-Foundation/physics-commons/issues/601).

## Potential and two normalizations

Outside the ball $P=-U=M/r$ by Newton's theorem. Inside, $P-a=G\rho$, with $G$ the zero-boundary inverse of $-\Delta/(4\pi)$ on the ball. This is the step using **both radial symmetry and the prescribed mass**. Integrating in velocity (scale by the square root of $P-a$) gives a positive constant times $r^{2\ell}(G\rho)^n$, and nothing outside. Set $Kz=wG(wz)$. In terms of $z=\rho/w$ the next shape is $(Kz)^n$ up to a positive scalar, since $w^{n+1}=r^{2\ell}$. The function $w$ may vanish at the origin only, a null set.

Pass temporarily to $z\ge0,\ \|z\|_q=1$ by rescaling. The transformed map on these directions is
$$Sz=(Kz)^n/\|Kz\|_{n+1}^n.$$
Indeed, the map on directions is homogeneous of degree zero after normalization. Converting a unit direction back by $\rho=Mwz/\int wz$ before computing the physical update gives exactly the same next direction. This identity does not assert homogeneity of the cutoff potential at varying masses.

## Strict Lyapunov function and compactness

$K:L^q\to L^{n+1}$ is compact: the Dirichlet solution maps bounded $L^q$ sets to bounded $H^1_0$ sets by duality and $q>6/5$, and $n+1<6$. Multiplication by $w$ is bounded. The symmetric bilinear form $\langle z,Kv\rangle$ is positive definite by the Dirichlet energy identity and injectivity of multiplication by $w$. All inner products below denote dual pairings. A nonzero nonnegative input produces a strictly positive potential inside by positivity of the Green function.

Write $D(z)=\langle z,Kz\rangle>0$. The unique maximizer of $\langle v,Kz\rangle$ on the unit $q$-ball is $Sz$, by equality in Hölder. Thus
$$D(z)\le \|Kz\|_{n+1}=\langle Sz,Kz\rangle\le\sqrt{D(Sz)D(z)}.$$
The first inequality is strict unless $Sz=z$. Consequently $D$ increases up to a finite limit and the normalizing denominators stay bounded away from zero along the orbit. Compactness of $K$ and continuity of $u\mapsto u^n$ from the nonnegative cone of $L^{n+1}$ to $L^q$ give precompactness of the tail. Every cluster point is fixed by continuity and strict increase off the fixed set.

## One possible limit

For a fixed direction set $y=G\rho$. Then
$$-\Delta y=C r^{2\ell}y^n,\qquad y>0\ \text{inside},\quad y(R)=0,\quad C>0.$$
It is regular at zero. To see this, $y\in L^6$. If $y\in L^{1/x}$ and $nx\ge2/3$, bound the Dirichlet potential by the whole-space Newton potential, truncated to distance $2R$ for the estimate. Young with reciprocal kernel exponent $1/3+\delta$ gives the next reciprocal exponent $nx-2/3+\delta$. Starting at $x=1/6$, take $0<\delta<(5-n)/6$ so this decreases by at least $(5-n)/6-\delta$ until $nx<2/3$. Then Hölder gives boundedness. The radial equation gives continuity, $y'(0)=0$ and $R^2y'(R)=-M$.

All these solutions are rescalings $y(r)=A Y(br)$, $A>0$, $b^{2+2\ell}=C A^{n-1}$, of the same central initial value problem with coefficient one and central value one. Uniqueness up to the first zero follows by integrating twice from zero:
$$Y(r)=1-\int_0^r t^{-2}\int_0^t s^{2+2\ell}Y(s)^n\,ds\,dt.$$
The integral operator is locally a contraction near one on a small interval, with ordinary ODE uniqueness thereafter. Existence of at least one cluster point has already supplied a finite first zero. Thus $b$ is fixed by $R$, and $A$ by the nonzero boundary derivative. This proves uniqueness of the normalized mass profile. Hence the full sequence converges, since its tail is precompact. The conversion back to mass is continuous at the positive limit by Hölder, which also gives the claimed $L^1$ convergence.
