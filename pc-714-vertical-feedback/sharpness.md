# Two different limits on prediction

Take $B>0$, $T>0$ satisfying (9) of [dynamics.md](dynamics.md). Fix $0<t_*\le T$. Write $L=M+1$. All lower bounds below allow **more** information than the primary forecast. Give the entire joint initial law on every horizontal frequency and $|n|\le M$, and in addition the entire initial two-point velocity tensor, including the tail. The missing information is the joint phase dependence involving high modes. The results do not cover arbitrary measurements outside this observation model.

Use the worst absolute error in a scalar prediction, or the worst norm of a vector error, over the stated initial laws. Two laws giving identical input information force error at least half their output distance for any common prediction. The upper bounds use only the finite measurements in [forecast.md](forecast.md), with its stated additional input for (14).

## 1. A large-scale energy and a large-scale flux

Let $e=(-1,2)$, $p=(2,0)$, $q=(0,1)$, $k=p+q=(2,1)$. Write $e_1,e_2$ for the horizontal unit vectors. For $\sigma=\pm1$ choose
$$
 U_\sigma(0)=a\left[e\sin(k\cdot x)
 +(e_2\cos(2x_1)+\sigma e_1\cos(x_2))\cos(L\zeta)\right],
 \qquad W_\sigma(0)=0 . \tag{15}
$$
In each law translate the entire initial field by a uniform point of the physical torus. These ensembles are homogeneous, solenoidal and mean zero. Translation commutes with the dynamics and leaves every modal energy and transfer unchanged. The copies have the same resolved law and the same full initial covariance, since only the sign on one pair of real waves changes and their Fourier support is disjoint from the others. The pathwise size (1) is at most $K a$ for an absolute $K$ independent of $L,N$ (for instance $K=1000$). We choose $a>0$ sufficiently small but independent of $L,N,\kappa$.

Consider the sum $E_{\pm k}$ of the two energies at $(k,0)$ and $(-k,0)$. Work before translation. The linear solution there is the sine of amplitude $a e^{-5\nu t}e$. The sole order-two contribution there is from the two high waves. In the negative convective derivative their cross term has sine coefficient $\sigma a^2(1,2)/4$ at $(k,0)$ before projection and heat, since the average of $\cos^2(L\zeta)$ is $1/2$. Projecting $(1,2)$ perpendicular to $(2,1)$ gives $3e/5$. The sum of the horizontal heat rates of the two high waves is $5\nu$. Thus the order-two sine amplitude is
$$
 \sigma\,\frac{3a^2}{20} e\,e^{-5\nu t} I_L(t),\qquad
 I_L(t)=\int_0^t e^{-2\kappa L^2 s}\,ds
 =\frac{1-e^{-2\kappa L^2t}}{2\kappa L^2}.
$$
This interaction also creates vertical frequency $2L$ with nonzero horizontal projection onto $e$. The initial vertical velocity is zero, but the projected forcing at $(k,2L)$ has nonzero vertical component. At the initial instant the term of order $a^3$ in the energy derivative of the low pair due to transfer is $\sigma 3a^3/8$. The opposite signed sum is on the high modes by energy conservation of the convection term. In particular there is genuine exchange in either direction.

### Control of all higher orders

Delete the high waves in (15) to get a reference linear shear with zero self-advection. For either sign compare each degree-$j$ solution term to that of the reference. A tree difference telescopes over its $j$ leaves. The changed heat leaf has $Y$ norm at most $2Ka/L^2$ and every other heat leaf has $X$ norm at most $2Ka$. Use (6) along the path from the changed leaf to the root and (4) elsewhere. With $b_a=8CKa\sqrt T\le1/2$ this gives
$$
 Y(V_j^\sigma-V_j^{\rm ref})\le (2Ka/L^2)\,j b_a^{j-1}.
$$
For $j\ge2$ the reference terms vanish. Thus at $t_*$ the velocity remainder from orders at least three has $L^2$ norm $O_{T,t_*}(a^3/L^2)$, since $\sum_{j\ge3}j b_a^{j-1}\le8 b_a^2$. Squaring, with the factor $1/4$ for the energy of a real sine, gives
$$
 E_{\pm k}^{\sigma}(t_*)=
 \frac{5a^2}4 e^{-10\nu t_*}
 +\sigma\frac{3a^3}{8}e^{-10\nu t_*} I_L(t_*)
 + O_{T,t_*}(a^4/L^2). \tag{16}
$$
The error is uniform in $L,N,\kappa$. Indeed $\nu\le4$ and $L^2 I_L(t_*)\ge(1-e^{-2t_*})/8$. Choose $Ka\le B$ and then reduce $a$ if needed so that the error is smaller than half the signed term. This proves a lower bound of order $L^{-2}$ for a fixed energy pair, also for the radial shell $|k_{\rm phys}|=\sqrt5$ once $NL>\sqrt5$. On that shell the other modes have no order-one amplitude and their energy is $O_{T,t_*}(a^4/L^4)$ by the same tree estimate. The Fourier coefficient of the trace of the homogeneous two-point function recovers the modal energy up to normalization, so there is a corresponding lower bound for uniform two-point recovery.

One also obtains this order for **net transfer across a fixed macroscopic cutoff**. Take the ball $|k_{\rm phys}|\le\sqrt5$ and $NL>\sqrt5$. Integrate its summed nonlinear transfer from 0 to $t_*$. Its leading term is
$$
 \sigma\frac{3a^3}{8}\int_0^{t_*} e^{-(10\nu+2\kappa L^2)s}\,ds . \tag{17}
$$
For the remainder, all testing modes in this ball have $n=0$ (the solutions have only multiples of $L$ in the vertical index). In the transfer expression move the derivative onto the tested modes. The vertical derivative there vanishes and the horizontal frequencies are bounded. Each resulting trilinear integral is bounded by an absolute constant times the product of the three $L^2$ norms, by the finite horizontal test support. In a degree sum at least four, one factor has degree at least two, with $L^1_t L^2$ norm bounded by the tree estimate above. The other factors are controlled in $X$ by (10) with $Ka$. Summing the convergent series gives $O_T(a^4/L^2)$. The signed term again dominates for a single small choice of $a$ since its integral is bounded below by $(1-e^{-2t_*})/(48L^2)$. The matching upper bound for this ball, when $N>\sqrt5$, follows directly from (11) with the derivative on the finite test support, now all at $n=0$ for the whole class. For that upper bound $N$ need only exceed the fixed physical cutoff. The sign for outward flux reverses (17).

## 2. Flux through a moving cutoff including the initial time

A different obstruction already occurs in an invariant transverse shear subclass. In the same variables take $x=x_1$ in this paragraph and set
$$
 U=(0,\operatorname{Re}(e^{iL\zeta} e^{-\kappa L^2t}g(x,t))),\quad
 W=a e^{-\nu t}\sin x,\qquad g(x,0)=a(1+\sigma e^{ix}).
 \tag{18}
$$
Again translate uniformly and compare the two signs. They satisfy the same information constraints and (1) for small $a$. The physical vertical velocity is $W/N$. Incompressibility and the absence of dependence on $x_2$ give exactly
$$
 g_t=\nu g_{xx}-iLa e^{-\nu t}\sin x\,g.
$$
The pressure is constant. By skewness of the potential, $\|g\|_2\le\sqrt2 a$. Denote by $g_j$ the horizontal coefficients. Then
$$
 \dot g_0=\frac{La}{2}e^{-\nu t}(g_1-g_{-1}),\qquad
 \|g-a(1+\sigma e^{ix-\nu t})\|_2\le\sqrt2 La^2 t .
$$
The latter follows by the mild equation and the heat contraction. In the physical ball of radius $NL$, the only modes carrying nonlinear transfer are the transverse pair of horizontal frequency zero at vertical frequencies $\pm NL$. The low vertical-velocity wave obeys pure heat. Therefore transfer into the ball equals
$$
 \frac{La}{4}e^{-(2\kappa L^2+\nu)t}
       \operatorname{Re}[\overline{g_0}(g_1-g_{-1})]
 =\sigma\frac{La^3}{4}e^{-(2\kappa L^2+2\nu)t}
 +O(L^2a^4t e^{-2\kappa L^2t}).
$$
Its time integral through $t_*$ is
$$
 \sigma\frac{La^3}{8(\kappa L^2+\nu)}
 (1-e^{-2(\kappa L^2+\nu)t_*})+O(a^4/L^2). \tag{19}
$$
This forces error of order $L^{-1}$ as $L$ grows, even for net signed transfer through one moving cutoff, even with the entire initial covariance. It matches (13). It is a worst-cutoff result, compatible with the better rate at a fixed large spatial scale.

For the uniform-in-time energy question, let $t_L=1/(\kappa L^2)$, which belongs to the forecast interval for sufficiently large $L$. The same estimates give
$$
 g_0(t_L)=a+\sigma\frac{a^2}{2\kappa L}
      +O(a^3/L^2+a^2/L^3).
$$
The pair energy $e^{-2}|g_0(t_L)|^2/4$ differs between the two signs by $e^{-2}a^3/(2\kappa L)+O_a(L^{-2})$. Thus with the additional initial spectrum, (14) has the correct worst-case order uniformly down to zero. Without that additional information unresolved initial energy cannot be recovered uniformly.

## 3. Scope of the rates

For fixed $B,T,t_*$ as above the upper and lower bounds match in the vertical resolution $M$ as $M$ grows. The horizontal cutoff and moment degree can increase logarithmically as specified in [forecast.md](forecast.md). No optimality in the number of moments, sampling design, horizontal regularity, size of $T$, or total computational cost is claimed. The lower bounds use pairs depending on $M$. The physical frequencies also vary with $N$. These are uniform prediction bounds over a class, not assertions about anomalous dissipation of a fixed initial datum.

## 4. A necessary and sufficient condition in physical units

Suppose we can measure the physical Fourier ball of radius $K_{\rm obs}$ at time zero. Use the whole joint law there for the lower bounds, together with the free initial two-point tensor. For the upper bounds it suffices to use finitely many moments there, of increasing degree. With $q=K_{\rm obs}/N$, the minimax errors are comparable to
$$
 (1+q)^{-2}\quad\text{for energy of the fixed pair at }t_*,\qquad
 (1+q)^{-1}\quad\text{for signed transfer integrated through }t_*
 \text{ as a curve over all cutoff radii}.
$$
These comparisons hold uniformly in $N,\kappa$ for fixed $B,T,t_*$. For the upper bounds take $H=\lfloor K_{\rm obs}/2\rfloor$ and $M=\lfloor q/2\rfloor$ in the forecast. This rectangle is inside the ball, and $e^{-H/2}\le C(1+q)^{-2}$ because $K_{\rm obs}\ge q$. Choose $J$ of order $1+\log(1+q)$ with $b^J\le (1+q)^{-2}$. For the lower bounds take $L=\lfloor q\rfloor+1$ in (15) and (18). Every high input lies strictly outside the observed ball. In (19) the magnitude of the displayed term is at least $a^3(1-e^{-2t_*})/(64L)$ for all $L\ge1$. Choosing $a$ sufficiently small absorbs the remainder uniformly, including bounded $q$.

In particular along $\nu=\kappa/N^2\to0$, the errors can tend uniformly to zero **if and only if**
$$
 \nu K_{\rm obs}^2\longrightarrow\infty .
$$
This equivalence concerns the initial spatial cutoff, with growing moment information allowed. It applies to these two targets even within homogeneous laws since both tests here are homogeneous. It also applies to full spectrum recovery at $t_*$ in sum norm by (11) and the fixed-pair lower bound. At bounded $q$ even the energy of the fixed large-scale pair remains uncertain. The observation bandwidth needed for vanishing error is higher than a fixed multiple of $1/\sqrt\nu$. For a fixed positive tolerance, the multiple can be chosen once, independently of viscosity.

The feedback test can simultaneously have appreciable viscous loss. Fix $L$ large enough that $e^{-2L^2t_*}\le1/2$ and then fix a small $a$. The two high waves in (15) initially carry a combined $a^2/4$ of energy out of $3a^2/2$ total. Their heat evolutions alone lose at least $a^2/8$ by $t_*$. The linear low wave cannot gain energy. By (10) with $Ka$ the energy difference between the nonlinear and linear solutions is $O_T(a^3)$ uniformly in $N,L$. Reducing $a$ gives actual energy loss at least $a^2/16$, hence at least $1/24$ of the initial total energy, while the two signed effects (16)–(17) persist. The energy identity identifies this loss with viscous dissipation. This uses a viscosity-dependent family of initial data.
