# Part II. Sharp viscosity power at fixed horizontal shear

## 4. A neighborhood estimate

Keep the conventions of [Part I](proof.md). Suppose $S(y)$ is time independent, possibly viscosity dependent, with uniformly bounded $H^2$ norm. Define
$e_x^2=[\|v_1-S\|_2^2]$, $e_y^2=[\|v_2\|_2^2]$. Then

$$
 D\le C\left(\nu^{1/3}+e_x^{2/3}+e_y^{2/5}\right) . \tag{6}
$$

Only the power of $\nu$ on the exact class is claimed sharp. The constants can also depend on the shear norm. The two error terms distinguish the direction of transport from motion across the layers.

Take times tending to infinity realizing the work limsup. Along a subsequence the velocity means converge weakly in $L^2$ and the quadratic flux means converge as finite measures, by the rms bound. Use overbars for these limits. The argument also works directly with finitely many modes at a time. The work against the horizontal deviation and against modes with $k_z\ne0$ costs $C(e_x+e_y)$ as in Part I. Test horizontal momentum against $(S,0,0)$ to see that $|(f_1,S)|\le C(\nu+e_x e_y)$, since $\langle v_2\rangle_{x,z}=0$ by incompressibility and mean zero. The test is valid by smooth approximation in $H^2$ in the one variable $y$.

Let $W$ be the projection of $\overline w$ on $|k_x|\le K$, and $F=\langle f_3\rangle_z$. Vertical momentum gives

$$
 -\nu\Delta W+S\partial_x W=F-P^x_{\le K}(\partial_x R_x+\partial_y R_y)
$$

with $R_x=\overline{\langle (v_1-S)v_3\rangle_z}$ and $R_y=\overline{\langle v_2 v_3\rangle_z}$ of total variation at most $U e_x,U e_y$ respectively. The vertical pressure gradient averages to zero. Since $S$ depends only on $y$, projection in $x$ is exact.

Apply the one-dimensional smooth filter $J=\chi(D_y/N)$ for $N\ge K$, with the same plateau convention as in Part I. Test against $JW$. The viscous cost is $C\nu N^2$. Advection by $S$ is skew and its filtering error satisfies
$\|[J,S]\partial_x W\|_2\le C\|S'\|_\infty K\|W\|_2/N$
by the first absolute moment of the convolution kernel. Moving the derivatives onto $J^2W$ in the stress terms costs
$C(N^{1/2}e_x+N^{3/2}e_y)$ by counting its Fourier modes and using $|k_x|\le K$. The forcing is unchanged. Hence

$$
 D\le C(\nu N^2+1/N+N^{1/2}e_x+N^{3/2}e_y+e_x+e_y+e_xe_y).
$$

Take $N=\min(\nu^{-1/3},e_x^{-2/3},e_y^{-2/5})$ with zero errors giving infinite candidates. When $N<K$ use the uniform work bound, which follows from the force estimate in Part I. This proves (6).

## 5. A steady exact family and its limiting constant

The passive equation is the steady sine-flow problem of [Shaw, Thiffeault and Doering, Section VI](https://arxiv.org/pdf/physics/0607270), up to phase and units. Their internal-layer calculation predicts the relevant powers. The discrete argument here proves the limiting constant for the fixed-rms Navier–Stokes family and realizes the upper exponent in (6).

Fix $a>0$ with $a^2/2<U^2$, put $\epsilon=\nu/a$, and use the unique periodic solution
$$
 \epsilon(1-\partial_y^2)q+i\sin y\,q=1 .
$$
Coercivity of the real part gives existence and uniqueness by the energy method (or the Galerkin construction below), and the equation gives smoothness. With $B^2=2(U^2-a^2/2)/\|q\|_2^2$, take $B>0$ and set

$$
 v=(a\sin y,0,B\operatorname{Re}(e^{ix}q(y))),\qquad
 f=(\nu a\sin y,0,a B\cos x).
$$

These are exact steady Navier–Stokes fields with constant pressure. The rms speed is exactly $U$ and the two force wavevector pairs are independent of $\nu$. Use $v$ itself as smooth initial data. Define

$$
 I=\int_0^\infty e^{-2s^3/3}\,ds .
$$

Then the long-time dissipation obeys
$$
 \lim_{\nu\downarrow0}\frac{D}{\nu^{1/3}}
 =\frac{(U^2-a^2/2)a^{2/3}}{2I}>0. \tag{7}
$$

The positive quantity here is the **rescaled** limit. The unscaled limit is zero.

### Discrete proof of the asymptotics

With Fourier convention $q(y)=\sum q_j e^{ijy}$, set $q_{-j}=r_j$ and $q_j=(-1)^j r_j$ for $j\ge0$. The truncation to $|j|\le m$ is given by
$$
 \epsilon r_0+r_1=1,\qquad
 r_{j-1}-r_{j+1}=2\epsilon(1+j^2)r_j,\quad 1\le j\le m,
 \qquad r_{m+1}=0. \tag{8}
$$
In fact starting from $r_m=1$, recursing backwards and normalizing at zero gives positive coefficients through $m$. Substitution proves the equations at both positive and negative indices. Taking the real part of the inner product with $q$ gives $\epsilon(\|q\|_2^2+\|q'\|_2^2)=r_0$ also at finite truncation. This bounds the $H^1$ norm for fixed $\epsilon$ since $r_0\le\|q\|_2$. Weak compactness and uniqueness give the infinite solution and pass nonnegativity to each coefficient. In the infinite recurrence each parity is decreasing in the weak sense.

Put $h=\epsilon^{1/3}$ and take $0<h\le1/2$. The odd terms are at most $r_1\le1$. To bound $r_0$ uniformly, put $m_0=\lfloor1/h\rfloor$. For $1\le j\le m_0$ the recurrence yields
$$
 r_{2j}\ge r_0-2h^3 m_0(1+4m_0^2)\ge r_0-10.
$$
If $r_0>10$, then
$1\ge r_1\ge 8 h^3(r_0-10)\sum_{j=1}^{m_0} j^2\ge (r_0-10)/3$.
Thus $r_0\le13$ and $r_1\to1$.

Interpolate the even and odd values separately, linearly at the nodes $x=jh$ with spacing $2h$ within each parity, extending the odd interpolant constantly to zero. On an interval centered at $jh$, the slope of the other parity's interpolant is exactly $-(h^2+(jh)^2)r_j$. Uniform bounds give compactness on each bounded interval. Integrating the slopes and passing to any locally uniform subsequential limit gives
$$
 E'=-x^2 O,\qquad O'=-x^2 E,\qquad O(0)=1.
$$
Boundedness on the half-line forces $E-O=0$ since the difference solves $d'=x^2 d$. Consequently both limits are $e^{-x^3/3}$ and $r_0\to1$. The entire family has this limit by uniqueness. The exact energy identity implies
$$
 h\sum_{|j|>M/h}|q_j|^2\le r_0/M^2,
$$
so local Riemann sums and the tail bound give $h\|q\|_2^2\to2I$. Finally $D=\nu a^2/2+a(U^2-a^2/2)r_0/\|q\|_2^2$, proving (7).

The same coefficients show that the vertical velocity tends weakly to zero, as $B\to0$ and every fixed coefficient stays bounded before normalization. The limit is a smooth horizontal Euler shear with zero defect. The vertical kinetic energy nevertheless stays fixed. This example separates weak loss of visible energy from persistent dissipation.
