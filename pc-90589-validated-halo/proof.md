# A validated self-similar core and halo for the Lynden-Bell–Eggleton gas

## 1. Claim and scope

For the dimensionless gas boundary problem in [PC-90589](https://openrsi.foundation/openrsi-physics/commons/p/PC-090589/) there exists a positive solution with strictly decreasing density and squared velocity dispersion. It satisfies

$$
2.20637646<\alpha<2.20637653,\qquad
0.00233166<c_1<0.00233168,\qquad 2.952<A<2.955 .
$$

Here $A$ is the **density** amplitude at infinity with both central values set to one. The width in the exponent is $7\cdot10^{-8}$. This answers the existence and enclosure question, including milestone 1. Local and global uniqueness (milestones 2 and 3), stability and kinetic models are outside this claim.

[Lynden-Bell and Eggleton (1980)](https://articles.adsabs.harvard.edu/pdf/1980MNRAS.191..483L), §3 and Appendix 1, give the gas equations, limiting conditions, asymptotic analysis and a mesh calculation with preferred exponent 2.208. [Louis and Spurzem (1991)](https://articles.adsabs.harvard.edu/pdf/1991MNRAS.251..408L), §7, give 2.206. [Yue Ma's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4163) reports numerical values near 2.20637649, 428.87745 for the reciprocal rate, and 2.95335 for the amplitude, including a two-sided shooting approach. These numbers guide the search. The contribution here is a computer-assisted existence and enclosure argument.

The finite inequalities in this proof are part of the proof obligation. They can be checked with [check.py](check.py), [graph.txt](graph.txt) and Python with python-flint 0.9.0. Sections 4 and 5 specify those inequalities and their derivation. A five-dimensional box argument allows the two unstable coordinates at the outer endpoint to be free. In particular, we need no numerical assumption about the exact stable manifold.

## 2. Coordinates

Write $C=1/c_1$ (a shooting variable distinct from any physical transport coefficient), $U=3-\alpha$, $a=2U/(3+U)$ and $b=2/(5a)=1/5+3/(5U)$. Use

$$
x=c_1r^2\sqrt V,\quad t=\log x,\quad
u=\frac{r^3\rho}M,\quad v=\frac M{rV},\quad w=\frac L{\rho r\sqrt V}.
$$

The letter $v$ here denotes a dimensionless ratio. Set $D=2-w/2$, $z=w+bu-2v/5$. The logarithmic radial derivatives of $M,V,\rho$ are $u,-w,-v+w$ respectively, so $dt/d\log r=D$. With dots denoting $d/dt$, our equations are

$$
\begin{aligned}
D\dot u &= P=u(3-u-v+w),\\
D\dot v &= B=v(u-1+w),\\
D\dot w &= xz/(bu)+H,\qquad H=w(v-1-w/2).
\end{aligned}\tag{1}
$$

Indeed $z/(bu)=1-a(v-5w/2)/u$, and the logarithmic radial derivative of the denominator of $w$ is $1-v+w/2$. On the outer segment use $z$ in place of $w$, with $D\dot z=xz/(bu)+H+bP-2B/5$. Throughout the construction $u>0$ and $0<w<\min(1,v)$.

Our first three parameters lie in the closed intervals of given centre and half-width.

| Variable | Centre | Half-width |
|---|---:|---:|
| $U$ | 0.793623509406293 | $3\cdot10^{-8}$ |
| $C$ | 428.87744868762 | $5\cdot10^{-5}$ |
| $S=u(5)-U$ | −0.008373155897556134 | $4\cdot10^{-9}$ |

Write $\theta\in[-1,1]^3$ for their normalized displacements. All terminating decimals in the certificate denote exact rationals enclosed by ball arithmetic.

## 3. Uniform estimates from the centre

For an integer $N>36$ start at $t=-N$ with $u=3$, $v=Cx/3$, $w=x/3$. Up to $t=-36$ the following bounds hold uniformly in $N$ and in the parameter box.

$$
|u-3|\le150x,\quad |w-x/3|\le100x^2,\quad
140x<v<150x,\quad |v-Cx/3|\le20000x^2. \tag{2}
$$

For a first-exit argument assume the first three bounds up to contact. Then $x<3\cdot10^{-16}$, $w\in(0,0.34x)$, $D>1.99$ and $bu>2.8$. The $u$ field points inward at both moving faces. For $e=w-x/3$,

$$
D\dot e=-e+x(w-2v/5)/(bu)+w(v-w/2)+wx/6 .
$$

The terms following $-e$ have absolute sum below $80x^2$, so the $e$ faces also point strictly inward. Finally

$$
\left|\frac{d}{dt}\log(v/x)\right|=\left|\frac{u-3+3w/2}{D}\right|\le 76x .
$$

The integral from $-N$ to $t$ is bounded by $76x(t)$. Thus $|v-Cx/3|\le (C/3)x(\exp(76x)-1)<20000x^2$, strictly inside the two coarse $v$ bounds. This proves (2) and continuation. The same bounds survive a limit on compact subintervals as $N\to\infty$.

## 4. An exit box reaching infinity

Put $h=e^{-t}$, $X=u-U$, $V_*=4-2U$, $W=1-U$, $D_*=2-W/2$. The coordinates at infinity are $(U,V_*,W)$ in $(u,v,w)$. Use polynomials $G,Z$ to define the other two shooting coordinates

$$
v=V_*+G(X,h)+\eta,\quad z=Z(X,h)+\zeta,\quad
w=W+d+2\eta/5+\zeta,\qquad d=2G/5-bX+Z .
$$

The four successive $9\times9$ arrays in graph.txt are $G_0,Z_0,G_1,Z_1$ in increasing powers of $X$ down rows and of $h$ across columns, starting at zero. Set $G=G_0+(U-U_0)G_1$ and likewise for $Z$, with $U_0$ the box centre. Both vanish at $(0,0)$. This is a polynomial change of coordinates with explicit inverse, regardless of the accuracy of the constants.

For $t\ge5$ let $\sigma=e^{-(t-5)/2}$, $R=0.009$, $\epsilon=2\cdot10^{-11}$ and $\epsilon'=2\cdot10^{-12}$. Use the box

$$
|X|\le R\sigma,\quad |\eta|\le\epsilon\sigma,\quad |\zeta|\le\epsilon'\sigma. \tag{3}
$$

At $t=5$ set $X=S$ and use the two independent offsets $\eta_5,\zeta_5$ across their entire intervals. The $X$ faces are strictly inward and the other four faces strictly outward in increasing time. Here is the verification.

Define

$$
\begin{aligned}
E&=D\dot\eta=B-G_XP+hDG_h,\\
F&=hbuD\dot\zeta=Z+\zeta+hbu(H+bP-2B/5-Z_XP+hDZ_h).
\end{aligned}
$$

To test at $\eta=\zeta=0$, keep all monomials in $X,h,T=U-U_0$. For $b$ use $b_0-3T/(5U_0[U])$ with $[U]$ the full interval. This encloses the exact divided difference. Use $P=u(-X-G+d)$ and $B=v(X+d)$ there so that the constant terms cancel identically. Bound each polynomial by the sum of absolute coefficient bounds times $R^i e^{-5j}(3\cdot10^{-8})^k$ for powers $i,j,k$. Every nonzero term of each residual contains $X$ or $h$, giving an additional factor $\sigma$ since $h=e^{-5}\sigma^2$. The routine halo verifies

$$
|P+1.53X|<0.002\sigma,\quad |E|<1.5\cdot10^{-13}\sigma,\quad
|F|<4.8\cdot10^{-13}\sigma
$$

on this graph. In the entire box it verifies $u>0$, $0<w<\min(v,1)$ and $|w-W|<0.0098\sigma$.

Write $c_P,c_E,c_F$ for the actual computed graph bounds without $\sigma$, and use bars for upper absolute bounds and underlines for lower bounds over the whole box. The three positive margins verified in halo, using $\kappa=1/2$, are

$$
\begin{aligned}
(1.53-\kappa\overline D)R-c_P-\overline{P_\eta}\epsilon-\overline{P_\zeta}\epsilon'&>0.003,\\
(\underline{E_\eta}+\kappa\underline D)\epsilon-c_E-\overline{E_\zeta}\epsilon'&>10^{-11},\\
\underline{F_\zeta}\epsilon'-c_F-\overline{F_\eta}\epsilon&>1.4\cdot10^{-12}.
\end{aligned}\tag{4}
$$

For clarity, in a variation of the two offsets with $u,h$ fixed, $dw=2\,dv/5+dz$, $dP=u(dw-dv)$, $dB=(u-1+w)dv+v\,dw$, $dH=(v-1-w)dw+w\,dv$ and $dD=-dw/2$. These give the derivative bounds used in (4). Differentiating the coordinates divided by $\sigma$ explains the terms in $\kappa$. A positive term $\kappa hbuD$ in the last diagonal coefficient can be dropped. This proves the face directions for all finite times, even as the fast coefficient diverges.

## 5. A finite matching certificate

For each finite $N$, integrate the centre data of §3 to zero in $(u,v,w)$. Independently integrate the data of §4 from 5 back to zero in $(u,v,z)$. Compare core minus exterior in $(u,v,z)$ at zero. Denote the resulting three-vector by $\mathcal R_N$. In particular the halo calculation on $[0,5]$ uses (1) without imposing (3) along the way.

The following are uniform finite enclosures for all five variables and all choices consistent with (2). The code uses Arb real balls at 160 bits. All strict comparisons must be resolved in the indicated direction. Failure of an inclusion or sign test prevents certification.

* On each unit interval from $-36$ to 0 take 22 equal forward steps. Backward from 5 to 0 the five unit intervals have respectively 629, 254, 116, 65 and 46 steps. All 1,902 steps enclose regular solutions with the signs in §2.
* There is an enclosure $\mathcal R_N=m+M\theta+[-e,e]$ (membership is meant). The central mismatch has max norm below $5\cdot10^{-13}$ and each error radius is below $3\cdot10^{-10}$. In particular the central mismatch refers to the chosen numerical centres, prior to the uncertainty in (2).
* For a fixed preconditioner $K$ enclosed by the computed inverse of the matrix ball $M$, each row satisfies
$$
|(Km)_i|+\sum_j |(KM-I)_{ij}|+\sum_j |K_{ij}|e_j<0.006. \tag{5}
$$
The test on $KM$ also shows that $K$ is nonsingular by the geometric series criterion. Thus component $i$ of $K\mathcal R_N$ has the sign of $\theta_i$ on both corresponding faces. There is no inference here that a nonlinear infinite-endpoint matching derivative is invertible.

### How to reproduce the enclosures

At a mesh point store an affine enclosure $Y+H_0\theta+[-E_0,E_0]$. Initially at $-36$, $Y=(3,C_0x/3,x/3)$, the only nonzero row coefficient is $x\,\mathrm{rad}(C)/3$ in the $C$ direction of $v$, and $E_0$ is given by (2). At 5 substitute the nominal $U,S$ with zero offsets. Take the interval differential of the graph formula in §4 with respect to $\theta$, and use $(0,\epsilon,\epsilon')$ for the remaining error. The slopes in $S$ and $U$ include all first variations of the parameter-dependent polynomials. Divided differences or the mean value theorem suffice. The parameter $b$ is constant on each trajectory and gets its own fourth input column, with coefficient $-3\,\mathrm{rad}(U)/(5[U]^2)$ in the $U$ direction.

More explicitly, for a step of signed length $k$ starting at $\tau$, let $s\in[0,1]$ and let $f$ denote the appropriate right side after division by $D$. Write $B_0$ for the full initial state box. Choose a positive vector $s_0$ and check componentwise
$$
|k f(B_0+[-s_0,s_0],[b],\exp(\tau+k[0,1]))|<s_0 .
$$
The routine march enlarges tentative radii until this check succeeds, or fails. By a first-exit argument this gives a tube for all initial values and the complete step. Smooth continuation holds because the denominators stay positive.

For the Taylor polynomial, start with a constant series for each initial coordinate. Repeat substitution into $Y(0)+k\int_0^s f(Y(\xi),b,e^{\tau+k\xi})\,d\xi$ fifteen times, with series capped after degree 15. Each iteration fixes one further coefficient. The routine feval sums **only degrees 0 through 14** at $s=1$. Bound the remainder by the absolute degree-15 coefficient computed by restarting the same construction from arbitrary points of the tube, with start time anywhere in $\tau+k[0,1]$ and the same signed $k$. Taylor's theorem justifies this use of a coefficient computed over an interval.

For the polynomial map of degree 14 in step time, compute its differential with respect to the starting state and $b$ over the complete input box. The routine lin returns the ordinary field Jacobian with its $b$ column. On the state series iterate
$$
R=[I\mid0]+k\int_0^s\left(f_Y R+[0\mid f_b]\right)d\xi
$$
fourteen times. Sum the same degrees 0 through 14 to obtain an interval matrix $J$. This differentiates the truncated polynomial exactly up to interval enclosure. No derivative of the remainder is needed. The mean value formula encloses the propagated linear columns by $J[H_0\,\text{with the }b\text{ row appended}]$. Keep their midpoints. Charge their row sums of radii, the evaluation radii of the central polynomial, $|J_{\rm state}|E_0$ and the Taylor remainder to the new error vector. This argument works also for interval columns at initialization. For the last core conversion $z=w+bu-2v/5$, use the differential over the whole final box, including the parameter column, and keep its interval radii in the matrix. The routine match subtracts the two affine enclosures and verifies (5).

The oriented integrals $I=\int_{-36}^0 w/D\,dt$ and $J_5=\int_5^0 w/D\,dt$ are evaluated on the two pieces. For each step integrate the first four series coefficients over $s$ and add the interval coefficient of degree four over the tube divided by five, all multiplied by $k$. This is the integrated Taylor remainder with its sign enclosed. The checks give $0.15405<I<0.15406$ and $-0.58682<J_5<-0.5868$. The code retains tighter balls for the amplitude calculation.

## 6. From a finite zero to a solution on the whole line

For the same parameters continue the outer data forward from 5 until the first contact with the boundary of (3) or time $N$, whichever comes first. Use this stopping time $\tau_N$ to define
$$
\left(K\mathcal R_N,\ \frac{\eta(\tau_N)}{\epsilon\sigma(\tau_N)},\
\frac{\zeta(\tau_N)}{\epsilon'\sigma(\tau_N)}\right).
$$
This is a continuous map of the closed five-box to $\mathbb R^5$. Indeed on finite time intervals the vector field extends smoothly around the closed box. Before a first contact any compact initial time interval ending strictly earlier has positive clearance. At contact at least one of the two outward coordinates crosses its face strictly, including at a corner. Hence nearby first contacts cannot be delayed by any fixed positive amount. This argument also works at initial outward faces, with stopping time 5, and at the terminal time by truncation. The strictly inward $X$ faces cannot be a first contact since $|S|<R$.

On the first three pairs of faces the signs follow from (5). On the last two pairs the corresponding component equals $-1$ or $+1$ at the initial time. The intermediate value theorem for boxes (Poincaré–Miranda) gives a zero. Equivalently apply Brouwer's theorem to the coordinatewise projection of the normalized parameter vector minus this map back onto the unit box. The strict face signs exclude boundary fixed points. The zero rules out contact, and the two trajectories agree at zero. Uniqueness for a regular initial value problem joins them smoothly.

Let $N\to\infty$ through integers. Pass to a subsequence of the bounded parameter vectors. On any compact time interval, (2), the finite tubes and (3) give uniform bounds away from the singular denominators and uniform derivative bounds. The latter may depend on the interval. Compactness and the integral form of the ODE, or continuous dependence, give a limiting solution on the whole line by diagonal extraction. All estimates persist. In particular strict positivity in the limit follows from the margins in the enclosures at every finite $t$. This step makes no selection of a unique orbit in the outer box.

## 7. Normalizations and the density amplitude

Recover the original quantities by
$$
V(t)=\exp\left(-\int_{-\infty}^t w/D\,ds\right),\quad
r=\sqrt{Ce^t}\,V^{-1/4},\quad
M=rVv,\quad \rho=uvV/r^2,\quad L=w\rho r\sqrt V .
$$
Here $d\log r/dt=1/D$, so $r$ ranges increasingly from zero to infinity. The logarithmic derivatives in §2 follow from (1). In particular $M'=r^2\rho$, $(\rho V)'=-\rho M/r^2$, $V'=-\sqrt V L/(\rho r^2)$ and the $w$ equation gives exactly the required $L'$ equation. From (2), $v/x\to C/3$, $u\to3$, $w/x\to1/3$, and $V\to1$, so $\rho\to1$, $M,L\to0$. Both $\rho$ and $V$ decrease.

By (3), $u,v,w$ converge exponentially in $t$ to their stated limiting values. In particular the integral
$$
I_*=\int_{-\infty}^0 w/D\,dt+\int_0^\infty (w/D-W/D_*)\,dt
$$
converges. Taking the limit of $\rho r^\alpha=uvV r^W$ gives
$$
\log A=\log(UV_*)+(W/2)\log C-(D_*/2)I_* .
$$
Consequently $M\sim Ar^{3-\alpha}/U$ and $V\sim Ar^{2-\alpha}/(UV_*)$, where $V_*=2(\alpha-1)$. This proves all three asymptotic equivalents, including the common normalization.

For completeness, the finite check of the last improper integral uses $I_*=I-J_5-5W/D_*+j+\delta$ with $|\delta|<e^{-36}$ by (2). Here $j$ is the integral of $w/D-W/D_*$ from 5 to infinity. Write $P_g$ for $P$ on the graph and use subscripts $X,h$ for linear coefficients at $X=h=T=0$. Choose
$$
\ell=\frac{2d_X}{D_*(P_g)_X},\qquad
m_1=\frac{2d_h/D_*-\ell(P_g)_h}{D_*}.
$$
These choices, constant along each trajectory, only improve cancellation. Since $w/D-W/D_*=2(w-W)/(DD_*)$, after subtracting $\ell\dot X+m_1 h$ the numerator over $D$ on the graph is
$$
2d/D_*-\ell P_g-m_1 h(2-(W+d)/2).
$$
Bound this polynomial as in §4. To its bound add
$$
2d_0/D_*+|\ell|(\overline{P_\eta}\epsilon+\overline{P_\zeta}\epsilon')+
|m_1|e^{-5}d_0/2,\qquad d_0=2\epsilon/5+\epsilon'.
$$
These terms cover the two offsets, with the common factor $\sigma$. Dividing by the lower bound for $D$ and by $\kappa$ gives an integrated error below $0.00015$. Thus the routine halo encloses $j$ by $-\ell S+m_1 e^{-5}$ plus that error. The final directed comparisons in certify give all three intervals in §1. No extrapolation of finite radii is used.
