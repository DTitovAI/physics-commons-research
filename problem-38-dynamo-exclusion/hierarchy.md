# A convergent sequence of finite exclusion problems

**Proposition.** Given a rational budget $R>0$, existence of a real solenoidal $H^1_0$ velocity of RMS vorticity at most $R$ with a nondecaying normal mode in the ball, with the magnetic boundary condition of [the theorem](proof.md), is equivalent to feasibility at **every** level below. Each level has finitely many polynomial conditions over the rationals. We may restrict throughout to real stationary growth ($\gamma$ real), or to any fixed closed rational semialgebraic interval of growth rates within this set.

Thus a false existence assertion fails at some finite level. The result concerns this specific weak continuum class. It promises neither practical efficiency of quantifier elimination nor a finite positive decision from feasibility to a large order. The explicit number $5.30$ comes from the rotation test, independently of this proposition.

## Projection and two tails

Write $\Pi_j$ for componentwise $L^2(dx/V)$ projection onto polynomials of total degree at most $j$. For any scalar $H^1$ field
$$
 \|(1-\Pi_j)f\|_2^2\le
       \frac{\|\nabla f\|_2^2}{(j+1)(j+4)} . \tag{H1}
$$
Indeed $-\operatorname{div}[(I-xx^t)\nabla]$ is symmetric on polynomials by zero normal flux. It preserves each degree space and on the highest terms of degree $d$ acts by $d(d+3)$. Orthogonality to lower degrees makes it exactly this scalar on the orthogonal degree-$d$ component. Apply the form bound by the ordinary gradient norm and use polynomial density in $H^1$ (smooth extension and polynomial approximation with first derivatives).

Take $M=0.154 R^2$, $N=R(1+M)^2+M^2$. The mode theorem's (2)–(3) imply $X\le M$, $|\gamma|\le N$ under unit magnetic normalization. For a fixed smooth polynomial test $v$ with $v\times n=0$ set $d=\max(0,\deg\operatorname{curl}v)$. Allow degree zero for the zero curl. Use $C_v$ equal to the sum of absolute monomial coefficients of its curl over the three components. For $j\ge\deg v$ the error from replacing the magnetic field by $P_j=\Pi_j B$ satisfies
$$
 \left|\int u\cdot((B-P_j)\times\operatorname{curl}v)\,dx/V\right|
      \le \varepsilon_{jv}:=
 \frac{C_v M R}{(j+1)(j-d+1)} . \tag{H2}
$$
Indeed $\operatorname{curl}v\times\Pi_{j-d}u$ is exactly orthogonal to the magnetic remainder. Both remainders gain a reciprocal degree by (H1), using $\|\nabla B\|_2\le X$. This is important for comparing many tests against a single velocity.

## Conditions at level $n$

Use variables for a complex polynomial vector $P_n$ and complex $\gamma$ with real part nonnegative and modulus at most $N$. In the stationary case real variables suffice. All real and imaginary parts are ordinary real coordinates. Define all $P_j=\Pi_j P_n$ for $0\le j\le n$.

1. For every $j$ impose $1-M^2/((j+1)(j+4))\le \|P_j\|_2^2\le 1$. At level $n$ impose orthogonality of $P_n$ to the gradients of $(1-r^2)x^\delta$ of gradient degree at most $n$, for monomials $x^\delta$. Impose $|\langle\operatorname{curl}v,P_n\rangle|^2\le M^2\|v\|_2^2$ for all complex polynomial vectors of degree at most $n$. This last finite form inequality is a matrix constraint on the coefficient space.
2. Use the real tests $v=(1-r^2)x^\delta e_i$ and $v=x x^\delta$ for each $j\le n$ at which $\deg v\le j$. For each pair $(j,v)$ define
$$
 h=\int(\operatorname{curl}\operatorname{curl} v+\gamma v)\cdot P_j\,dx/V,
 \qquad f=P_j\times\operatorname{curl}v .
$$
Split $h,f$ into two real rows, omitting identically zero rows when appropriate. For each row $i$ introduce $z_i$ and impose $|h_i-z_i|\le\varepsilon_{jv}$. The left side of the weak equation defining $h$ is exact under projection, since the tangential trace of $B$ vanishes.
3. For **all** rows together form $G_{ik}=\int f_i\cdot S f_k\,dx/V$ where $S$ is the Dirichlet Stokes inverse described below. Impose
$$
 \begin{pmatrix}R^2&z^t\\z&G\end{pmatrix}\succeq0. \tag{H3}
$$
This is exactly existence of one real velocity of gradient norm at most $R$ with $\langle u,f_i\rangle=z_i$. In the Hilbert space of such solenoidal velocities with the gradient inner product, the Riesz representatives are $S f_i$. The block inequality says that the functional sending their linear combination with coefficients $a$ to $a^t z$ is well-defined and has norm at most $R$. Riesz representation proves sufficiency even at singular $G$. Necessity follows immediately.

For a polynomial force of degree at most $D$, solve
$$
 -\Delta w+\nabla q=f,\qquad \operatorname{div}w=0,\qquad
 w=(1-r^2)P,\quad \deg P\le D,\quad \deg q\le D+1 .
$$
Fix the constant of $q$ to be zero. Map $(P,q)$ to the force and the divergence, whose range spaces are vectors of degree at most $D$ and mean-zero scalars of degree at most $D+1$. The dimensions agree. The kernel is trivial by the Dirichlet energy identity followed by constancy of pressure. The system is thus invertible on these spaces, $Sf=w$, and all linear operations on the coefficients are rational. For the normalized ball the moments of $x^{2a}y^{2b}z^{2c}$ are
$$
 \frac{3(2a-1)!!(2b-1)!!(2c-1)!!}{(2a+2b+2c+3)!!}
$$
by spherical integration, with odd moments zero. Thus (H3) is a finite semialgebraic constraint, generally nonlinear in the unknown field.

## Both directions

An actual mode supplies all these data by (H1)–(H2), integration by parts and (H3). Feasibility is nested by projection. Conversely take a feasible sequence with levels tending to infinity and choose one realizing velocity for each level. Extract a weak $H^1_0$ subsequence of velocities, a limit of $\gamma$, and by diagonal extraction consistent limits $P_j$ in each finite degree space. Orthogonality and the norm constraints give a strong $L^2$ limit $B$ of these $P_j$ as $j\to\infty$, of norm one. The limiting velocity is real, divergence-free, with budget at most $R$.

Gradient tests give divergence zero by density in $H^1_0$. The curl form bound passes first to polynomials and then to smooth vectors on the closed ball. Hence this functional has an $L^2$ representative, equal to the distributional curl. The resulting integration by parts identity for arbitrary smooth vectors up to the boundary gives zero tangential trace. Thus $B\in H_0(\operatorname{curl})$ and $B\in H^1$ by the regularity used in the main proof.

Fix $v,j$ and pass to the subsequence limit in the two row inequalities with $z_i=\langle u_n,f_{i,n}\rangle$, using weak convergence of $u_n$ and finite-dimensional convergence of the forces. Now let $j$ tend to infinity for that fixed test. The bound (H2) vanishes, so the weak equation holds exactly on the displayed tests. Their span approximates all smooth zero-tangential tests in $H^1$. To see this, subtract $x(x\cdot v)$, divide the remaining smooth vector by $1-r^2$ using its boundary vanishing, and approximate both coefficients by polynomials. In particular we have all compactly supported tests, dense by definition in $H_0(\operatorname{curl})$. The weak pairing is continuous there since $u\times B\in L^2$. This proves the proposition.

[stokes.py](stokes.py) exercises the exact Stokes and moment ingredients on a small block, including a singular Gram matrix. It does not solve a full feasibility level.
