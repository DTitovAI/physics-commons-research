# Expanding data and stability from coarse measurements

## 1. Two increasing characteristic variables

**Theorem 4.** Let $\theta=(\gamma-1)/2$ and $c=\sqrt{a\gamma}\rho^\theta$. Suppose the physical data admit bounded nondecreasing functions $w_0,z_0$ on the line with $w_0\ge z_0$ and

$$
 u_0=(w_0+z_0)/2,\qquad c_0=\theta(w_0-z_0)/2 .
$$

In vacuum this requires a compatible choice of the otherwise free velocity. Jumps are allowed. The Euler equations have exactly one bounded physical entropy solution from these data. At positive times one can choose the same variables locally Lipschitz, with

$$
 0\le w_x,z_x\le\frac1{\min(1,(1+\theta)/2)t}.
$$

This is a separate expanding class from the [compressing clouds](clouds.md). A bound on masses and momenta alone in small cells gives the quantitative comparison in Section 2 below.

**Proof.** Smooth $w_0,z_0$ by positive convolution on scale $\epsilon$, adding $\epsilon$ to the first and subtracting $\epsilon$ from the second. Solve the diagonal equations

$$
 w_t+(\alpha w+\lambda z)w_x=0,\qquad
 z_t+(\lambda w+\alpha z)z_x=0,\qquad
 \alpha=(1+\theta)/2,\quad\lambda=(1-\theta)/2.
$$

These are just the Euler equations in positive density variables, with speeds $u+c,u-c$. Local smooth solutions follow by characteristics. To recall the continuation argument, freeze the two speeds at the previous iterate and transport the initial data. On a sufficiently short interval the differentiated transport formula bounds first derivatives by twice their initial bound. A second differentiation bounds second derivatives on a possibly shorter interval. Differences of the iterates contract in the sup norm by integration along characteristics for time small compared with the reciprocal first-derivative bound. Uniform second-derivative control gives convergence of first derivatives, and higher derivatives follow by smooth transport. For continuation each higher derivative satisfies a linear transport system with coefficients bounded by first derivatives and sources from lower orders, so bounded first derivatives on finite intervals suffice.

The values stay in their initial ranges. Write $P=w_x$, $S=z_x$. Along the corresponding families,

$$
 D_+P=-P(\alpha P+\lambda S),\qquad
 D_-S=-S(\alpha S+\lambda P).
$$

Both stay nonnegative. If $\lambda\ge0$ each slope is bounded by the Riccati comparison with coefficient $\alpha$. For $\lambda<0$, at a first contact of a slope with a common upper barrier $b$ the right side is at most $-(\alpha+\lambda)b^2=-b^2$. These comparisons on the line can be justified with a strict positive barrier solving $b'=-\min(1,\alpha)b^2+\xi$, starting above both suprema. Spatial derivatives vanish at infinity for the smoothed initial profiles (convolutions of finite measures), and on each compact time interval this persists by bounded speeds and the differentiated equations. Let $\xi$ decrease to zero. The difference $w-z$ obeys $(\partial_t+u\partial_x)(w-z)=-\theta u_x(w-z)$ and stays uniformly positive on each finite interval for fixed $\epsilon$. This proves global smooth existence and the displayed bound.

Speeds are uniformly bounded, so the time derivatives of both invariants are also bounded on strips away from zero. Compactness gives local uniform subsequential convergence there. All entropy equalities pass in distributions by continuity on bounded physical cones. To check the initial trace, each invariant at $t$ is between its own smoothed initial values at $x\pm Ct$ by characteristics and monotonicity. At almost every $x$ the original invariants are continuous, which gives the local strong trace by squeezing and bounded convergence. The same reasoning applies to density and momentum.

For uniqueness apply [Theorem 1](proof.md) with the smooth approximants as references. Their velocity derivative is nonnegative and $K=0$. The initial relative energy on any compact interval tends to zero for every competitor from the same data. Thus (5) in that proof applies. This proof allows vacuum and arbitrary bounded competing flows without tracing their characteristics.

## 2. A forecast estimate from initial primitives

Compare two solutions as in Theorem 4, writing $Y_i=(\rho_i,m_i)$, $B_i=H'(\rho_i)$, $U_i=(w_i+z_i)/2$. On a common compact interval $I=[-R-Ct,R+Ct]$ containing the backward cone base, define

$$
 d_I=\sup_{y\in I}\left|\int_{\inf I}^{y}(Y_1(0,x)-Y_2(0,x))\,dx\right|.
$$

With bounds depending only on $a,\gamma$ and common initial bounds of the invariants, we have, for almost every $t$,

$$
 \int_{-R}^{R}\!\!
 \left[\tfrac12(\rho_1+\rho_2)(U_1-U_2)^2+
 (B_1-B_2)(\rho_1-\rho_2)\right](t,x)\,dx
 \le C_1 d_I. \tag{12}
$$

Here both $C$ and $C_1$ can be chosen uniformly in time. First apply (3) to each solution with smooth approximations of the other as comparison and pass to the limit on both slices. The sum of the two relative densities is exactly the integrand in (12), also equal to

$$
 \left[(B_1-U_1^2/2)-(B_2-U_2^2/2)\right](\rho_1-\rho_2)
 +(U_1-U_2)(m_1-m_2).
$$

At zero time each coefficient is bounded with bounded total variation in terms of the invariant bounds alone. Indeed $B=c^2/(\gamma-1)$ and $U$ is the mean of the two monotone functions. Integration by parts with the initial primitives, retaining the endpoint term, proves (12). Passing only at rational radii and then taking limits permits arbitrary radii. The estimate controls the same physical variables as (3) even if density itself has infinite variation.

If both initial states have the same mass and momentum integrals on each cell of a mesh of width $h$, then $d_I\le C_2 h$ because only two partial cells matter. This linear order in (12) is sharp uniformly down to short positive times. Take density one throughout and on a single cell use either a midpoint velocity step from zero to one or a linear ramp between those values, constant on the respective sides outside the cell. Both pairs of invariants are nondecreasing and the cell integrals agree. The initial integral of the symmetric relative energy over that cell is $h/12$. Strong local attainment, or the characteristic squeeze above, gives at least $h/24$ at sufficiently small positive times. No sharpness at a fixed positive time is asserted.
