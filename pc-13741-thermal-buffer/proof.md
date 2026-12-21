# When is a logarithmic thermal buffer necessary? An exact XX-chain asymptotic for two-dimensional annuli

Denis Titov (Independent researcher) · Physics Commons PC-13741 · natural logarithms

## 1. The existing answer and the additional claim

For the **full** tripartition in the question the answer to proportional scaling is already yes by [Nishikawa and Kuwahara, Theorem 1, Eq. (4)](https://arxiv.org/abs/2612.29166), a preprint submitted on 17 December 2026. With uniform local dimension, interaction range, incident strength and degree, their bound in a regular two-dimensional geometry gives
$$
 I(A:C|B)\le C_\beta R\exp(-c_\beta w)
$$
for inner radius $R$ and width $w$, since the interaction-graph distance is at least a constant times $w$ up to a bounded offset. Thus any fixed positive ratio works, and so does a sufficiently large multiple of $\log R$. This uses their theorem as stated. No new proof or priority for this upper bound is claimed. The earlier [Yang estimate](https://arxiv.org/abs/2609.38007) also addresses local reductions, which are not the setting here.

**Additional result.** The logarithmic order in this global guarantee is necessary in the class in the question. For an explicit nearest-neighbor spin Hamiltonian on the square lattice, write
$$
      \kappa=\operatorname{arsinh}(\pi/(2\beta)),\quad q=e^{-\kappa}.
$$
At every fixed $\beta>0$ as $w\to\infty$, $w\le M R$ for fixed $M$, the CMI is of order
$$
 \begin{array}{ll}
 \Theta_\beta(R\,w^{-1/2}e^{-2\kappa w}) &\text{square with parallel sides},\\
 \Theta_{\beta,M}(R\,w^{-1}e^{-2\kappa w}) &\text{Euclidean disk}.
 \end{array}                                                           \tag{1}
$$
There is an exact leading constant for each crossing chain, uniform even in the lengths of its two ends. In particular a bound with a boundary prefactor and decay length independent of the geometry must allow length at least $(2\kappa)^{-1}\sim\beta/\pi$ at low temperature in these lattice units. We take large distance at each fixed temperature first. There is no claim to a universal sharp coefficient.

## 2. A finite-path formula

Use an open chain with $N=a+w+c$ spins, $a,c\ge1$, divided into consecutive intervals $A,B,C$ of these lengths. Its Hamiltonian is
$$
                H=\tfrac12\sum_{j=1}^{N-1}(X_j X_{j+1}+Y_j Y_{j+1}).
$$
Let $T$ be the path adjacency matrix with unit off-diagonal entries, $f(x)=(1+e^x)^{-1}$, $F=f(\beta T)$, and $F_u=f(\beta T-u1)$. Jordan–Wigner gives unit hopping with no closing bond. For any consecutive interval $D$ the spin entropy is $\operatorname{tr}h(F_{DD})$, with $h(t)=-t\log t-(1-t)\log(1-t)$. Indeed after diagonalizing the hopping matrix, mode occupations are independent with means $f(\beta\epsilon)$. Even products of interval fermions cancel the common exterior parity string and odd means vanish. The Wick rule therefore restricts to the interval, where diagonalizing the compressed covariance gives independent occupations again. See also [Peschel](https://arxiv.org/abs/cond-mat/0212631). All four entropies needed are on intervals. No disconnected spin reduction is treated as a fermionic compression.

The scalar identity
$$
 h(t)=\int_0^\infty\log\frac{(s+t)(s+1-t)}{s(s+1)}\,ds
$$
follows by differentiation and evaluation at zero. Conjugation by the alternating sign matrix takes $T$ to $-T$ and $F$ to $1-F$, including on all compressions. Hence the two variable log determinants contribute equally. Put $G=(s1+F)^{-1}$ and $W=G_{AA}^{-1/2}G_{AC}G_{CC}^{-1/2}$. Jacobi's complementary minor identity gives
$$
 \frac{\det(s1+F)_{AB}\det(s1+F)_{BC}}
 {\det(s1+F)_B\det(s1+F)}
 =\frac{\det G_{CC}\det G_{AA}}{\det G_{A\cup C,A\cup C}}
 =\det(1-W^*W)^{-1}.
$$
The subscripts on determinants indicate principal submatrices taken before the determinant. Therefore $I_{a,w,c}=2\int_0^\infty-\log\det(1-W^*W)\,ds$.

Use $u=\log(1+1/s)$, so $|ds|=s(1+s)du$ and
$$
     G=s^{-1}(1-F_u/(1+s)),\qquad G_{AC}=-(F_u)_{AC}/[s(1+s)].
$$
Then with $\|\cdot\|_F$ the Frobenius norm,
$$
 2\int_0^\infty e^{-u}\|(F_u)_{AC}\|_F^2du
 \ \le I_{a,w,c}\le\
 2\int_0^\infty e^{u}\|(F_u)_{AC}\|_F^2du.                              \tag{2}
$$
For the lower bound use $-\log(1-x)\ge x$ and $G\le s^{-1}1$. For the upper bound use $-\log(1-x)\le x/(1-x)$ for $0\le x<1$. The resulting trace is
$$
 \operatorname{tr}\!\left[
 G_{CA}G_{AA}^{-1}G_{AC}
 (G_{CC}-G_{CA}G_{AA}^{-1}G_{AC})^{-1}\right].
$$
Both inverse factors are bounded by $(1+s)1$ since $G\ge (1+s)^{-1}1$ and the Schur complement inherits this lower bound by minimization. This proves (2). The weights in (2) agree at zero, which will determine the constant.

## 3. The crossing-chain asymptotic

Define
$$
 m=w+2,\qquad b=\frac{\sinh\kappa}{4\beta^2\cosh^3\kappa},\qquad
 D_h=\sum_{r=0}^{h-1}q^{2r}(1-(-q^2)^{h-r})^2.
$$
We prove, uniformly in positive integers $a,c$,
$$
 I_{a,w,c}=
 \frac{2\sqrt{\pi}}{\beta^2\sqrt b}\,
 \frac{D_aD_c}{(1+q^2)^2}\,
 m^{-1/2} e^{-2\kappa m}
 \big(1+O_\beta(m^{-1/2})\big).                                         \tag{3}
$$
The numbers $D_h$ lie between $(1-q^2)^2$ and $4/(1-q^2)$ and tend to $1/(1-q^2)$ by dominated convergence.

**Pole isolation.** For $z\notin[-2,2]$, let $\zeta+\zeta^{-1}=z$, $|\zeta|<1$. Solving the second-order recurrence with Dirichlet endpoints at $0,N+1$ (or substituting into the inverse) gives for $i\le j$
$$
 {\cal R}_{ij}(z)=[(z1-T)^{-1}]_{ij}
 =\frac{\zeta^{j-i+1}(1-\zeta^{2i})(1-\zeta^{2(N+1-j)})}
 {(1-\zeta^2)(1-\zeta^{2N+2})}.
$$
Write $i=a-r$, $j=a+w+1+t$, with $0\le r<a$, $0\le t<c$. Thus $j-i+1=m+r+t$. Ellipses $|\zeta|=e^{-v}$ have semiaxes $2\cosh v,2\sinh v$. In the contour formula for $F_u$ the function $f(\beta z-u)$ has simple poles $(u+(2l+1)i\pi)/\beta$ of residue $-1/\beta$.

For $0\le u\le\delta$ choose one fixed $v$ strictly between $\kappa$ and $\operatorname{arsinh}(3\pi/(2\beta))$, taking $\delta>0$ small enough that just the two nearest poles lie inside. With $z_+=(u+i\pi)/\beta$, moving the contour out gives
$$
      (F_u)_{ij}=(2/\beta)\Re {\cal R}_{ij}(z_+)
                     + O_\beta(e^{-v(m+r+t)}).                        \tag{4}
$$
For $u\ge\delta$ choose a different $v'>\kappa$ sufficiently close to $\kappa$ that even the nearest pair stays outside: at $u=\delta$ the sum of squared normalized ellipse coordinates exceeds one for $v'=\kappa$, and increases with $u$. Subtract 1 from the scalar function, which does not change an off-diagonal entry. It is uniformly $O_\beta(e^{-u})$ on this second contour by compactness and the large-$u$ bound. Thus
$$
             |(F_u)_{ij}|\le C_\beta e^{-u-v'(m+r+t)}
                    \quad (u\ge\delta).                                \tag{5}
$$
In particular even the upper weight in (2) gives an exponentially smaller tail after summing the geometric series in $r,t$.

**The endpoint of the integral.** Near zero put $\zeta(z_+)=e^{-\lambda(u)}$ with $\lambda=k+i\theta$. Directly from $2\cosh\lambda=(u+i\pi)/\beta$,
$$
 \lambda(0)=\kappa+i\pi/2,\qquad
 \lambda'(0)=-i/(2\beta\cosh\kappa),\qquad\lambda''(0)=b>0.
$$
Shrink $\delta$ if needed (and then choose $v'$). We have $k\ge\kappa+b u^2/4$, $k'\ge0$, and $|\theta'|$ bounded away from zero. In the main term of (4) replace $1-\zeta^{2N+2}$ by one, with exponentially small relative error for the complex resolvent since $N\ge m$. Write
$$
   H_{rt}(u)=\frac{\zeta^{r+t}(1-\zeta^{2(a-r)})(1-\zeta^{2(c-t)})}
                       {1-\zeta^2},\quad
   D(u)=\sum_{r,t}|H_{rt}|^2,\quad E(u)=\sum_{r,t}H_{rt}^2 .
$$
The functions $D,E$ and their first derivatives are bounded uniformly in $a,c$: $|\zeta|\le q<1$, $\lambda'$ is bounded and $\sup_{l\ge1}l q^{2l}<\infty$, leaving at most a constant times $(1+r+t)q^{2(r+t)}$ per differentiated summand. At zero $D(0)=D_aD_c/(1+q^2)^2$.

Squaring the real part in (4) and summing now gives
$$
 \|(F_u)_{AC}\|_F^2=\frac{2}{\beta^2}e^{-2mk(u)}
     \big[D(u)+\Re(e^{-2im\theta(u)}E(u))\big]
      +O_\beta(e^{-(2\kappa+\eta)m})
$$
for some $\eta>0$. Indeed the cross error is bounded by a geometric sum with exponent $v+\kappa>2\kappa$, and the denominator correction is smaller by $O(q^{2N+2})$ at the level of the uniform bound.

For either weight $e^{\pm u}$ the oscillatory integral is $O_\beta(e^{-2\kappa m}/m)$. Integrate by parts once against the phase, using $1/\theta'$ with bounded derivative and the uniformly bounded total variation of $e^{-2m(k-\kappa)}$ on this interval. For the other term set $x=\sqrt{2(k(u)-\kappa)/b}$, a smooth one-sided coordinate with $x'(0)=1$. The resulting amplitude is $D(0)+O_\beta(x)$ uniformly, so the integral is
$$
 e^{-2\kappa m}\left[D(0)\frac{\sqrt\pi}{2\sqrt{bm}}+O_\beta(m^{-1})\right].
$$
Combining the factors $2$ in (2) and $2/\beta^2$ from squaring gives (3). In particular even if an individual matrix element cancels at $u=0$ for one parity, discarding the oscillations pointwise would be unjustified. It is the integrated leading term that is independent of parity.

## 4. Embedding in one fixed two-dimensional interaction

Take the square box $[-L,L]^2\cap\mathbb Z^2$ with $L=2(R+w)$ for integers $R,w$. Use a qubit per site and exactly the above XX bonds from $(x,y)$ to $(x+1,y)$ for $0\le x<L$. This is the restriction of one fixed half-plane interaction, independent of $R,w$. Each term has norm one and the incident degree is at most two. No translation symmetry or connectivity is assumed in the problem. Left-half sites are idle. The Gibbs state factors over the horizontal paths and idle spins. Each term of the CMI adds over factors. Rows with no $A$ contribute zero.

For square disks of radii $R,R+w$ in the maximum norm, the $2R+1$ crossing rows all have $a=R+1$, buffer length $w$ and $c=L-R-w$. The total is exactly $(2R+1)I_{a,w,c}$. For round disks, row $|y|\le R$ has
$$
 a_y=\lfloor\sqrt{R^2-y^2}\rfloor+1,\qquad
 w_y=\lfloor\sqrt{(R+w)^2-y^2}\rfloor-\lfloor\sqrt{R^2-y^2}\rfloor,
 \qquad c_y=L+1-a_y-w_y\ge1.
$$
Before rounding, the width is the integral from $R$ to $R+w$ of $(1-y^2/s^2)^{-1/2}$ (improper at an endpoint if needed). Since $(1-t)^{-1/2}\ge1+t/2$,
$$
       w_y\ge w+\frac{w y^2}{2(1+M)^2R^2}-1 .
$$
For $|y|\le R/\sqrt w$ the reverse estimate $w_y\le w+O(1)$ follows from the same integral for $w\ge2$. Apply (3) to each crossing row. Summing a discrete Gaussian bounds the effective number of rows above by $O_{\beta,M}(1+R/\sqrt w)$, and the central window supplies $\Omega(R/\sqrt w)$ of them with bounded excess width. As $w\le MR$, this proves (1).

In particular for the round disk, along such sequences with $w\to\infty$, the CMI tends to zero **if and only if**
$$
                  2\kappa w+\log w-\log R\longrightarrow+\infty .
$$
It stays bounded above and away from zero when this expression is bounded, and diverges when the expression tends to $-\infty$. For the square replace $\log w$ by $\tfrac12\log w$. Thus at $w=(\log R-\alpha\log\log R)/(2\kappa)+O(1)$ the order-one windows occur at $\alpha=1$ and $\alpha=1/2$, respectively. For any fixed positive ratio the rate per unit width is exactly $2\kappa$. This also gives the lower constraint on a uniform exponential length stated in Section 1 by taking $w=R\to\infty$, then varying $\beta$. All conclusions here concern the full tripartition; no sites beyond $C$ have been traced away.
