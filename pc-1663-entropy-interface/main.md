# A counterexample with only the distributional initial datum

**PC-1663 · Main theorem · Denis Titov, Independent researcher**

## 1. Result

**Theorem.** There exist a $C^\infty$ flux on all of $\mathbb R^3$ with three distinct real characteristic speeds at every state, a smooth entropy pair with everywhere positive definite entropy Hessian, and a compactly supported piecewise constant initial datum, for which **there is no essentially bounded entropy weak solution even on $0<t<2$**.

We use precisely the following weak requirements. The vector equation includes the initial integral with the prescribed datum. The single entropy inequality is imposed against nonnegative compactly supported tests **only in $t>0$**. There is no initial entropy requirement, strong initial trace, BV restriction on a competitor, or assumed trace across a discontinuity. We will need only smooth tests among the permitted $C^1$ tests.

This refutes the universal claim in [PC-1663](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1663). The theorem applies to a specially constructed system with a stationary field. It gives no counterexample for the physical non-isentropic Euler equations. The two nonstationary speeds may approach each other at infinity and the entropy has no required uniform lower Hessian bound there. All structural claims are pointwise at every finite state.

**Strategy.** One state is stationary. On its left side, linear transport prescribes the incoming solution, including its entropy, at a vertical interface. On the right we can therefore use space as the evolution variable with both boundary terms already known. A critical expansion originates at a strictly positive physical time. A relative entropy estimate with time-singular but sufficiently small coefficient rules out all bounded alternatives to that expansion. This distinction between an interior interface and the original initial line is essential.

## 2. Auxiliary functions and tail bounds

Use the smooth cutoff factor

$$
 \omega(r)=
 \begin{cases}1,&r\le0,\\ \exp(-r\exp(-1/r)),&r>0.\end{cases}
$$

It is positive, at most one, and $\omega(r)\le \exp(1-r)$ for $r>0$ by $\exp(-1/r)\ge1-1/r$. Set $N=32$ and

$$
 \begin{aligned}
 c(v)&=(1+\exp v)^{-1},& a(v)&=c(v)^2\omega(-N-v),\\
 p(v)&=\int_v^\infty a(j)\,dj,& e(v)&=\int_v^\infty p(j)\,dj,\\
 \phi(u)&=\int_0^u\omega(|j|-N)\,dj,&
 g(u)&=\int_0^u\phi(j)\,dj .
 \end{aligned}
$$

Thus $e'=-p$, $e''=a$, $g'=\phi$, $g''=\phi'$, and $0<a,\phi'\le1$. The absolute value in the cutoff has no effect near zero. We have $\phi(u)=u$ for $|u|\le N$. For $v\ge-N$,

$$
 h(v)=\log(1+\exp(-v)),\quad h'=-c,\quad
 p=h-c,\quad p'=-c^2,\quad p''=2c^2(1-c)>0.
$$

The following global bounds will be useful.

$$
 0<p<36,\qquad |\phi|<35,\qquad
 |e(v)+v p(v)|=\left|\int_v^\infty j a(j)\,dj\right|<612. \tag{1}
$$

Indeed on $j>0$ use $a(j)\le e^{-2j}$, on $[-N,0]$ use $a\le1$ and on $j<-N$ use $\omega(-N-j)\le\exp(1+N+j)$. The three bounds are at most $1/2+N+\exp(1)$, $N+\exp(1)$, and $1/4+N^2/2+(N+1)\exp(1)$, respectively.

For $W=(v,u)$ define a side entropy, flux and entropy flux

$$
 B(W)=e(v)+g(u),\quad
 f(W)=(-\phi(u),p(v))=M\nabla B(W),\quad
 Q(W)=p(v)\phi(u),\qquad M=\begin{pmatrix}0&-1\\-1&0\end{pmatrix}.
$$

In particular $Q=\nabla B^T M\nabla B/2$ and $DQ=DB\,Df$.

## 3. The three conservation laws and their entropy

The physical state is $(X,y)\in\mathbb R^2\times\mathbb R$. Write $b=\cos(\pi y/2)$ and $j=\sin(\pi y/2)$. Define $W=W(X,y)$ by inverting

$$
 X=G(W,y)=\big((3+b)v,3u\big)+j f(W). \tag{2}
$$

For each $X,y$ there is exactly one $W$. Indeed $W\mapsto\operatorname{diag}((3+b)^{-1},1/3)(X-jf(W))$ has Lipschitz constant at most $1/2$. The Jacobian

$$
 A=G_W=\begin{pmatrix}3+b&-j\phi'\\ -ja&3\end{pmatrix}
$$

has discriminant $b^2+4j^2a\phi'>0$, positive trace and determinant $3(3+b)-j^2a\phi'\ge5$. Hence (2) defines a smooth global inverse. The ordinary flux and equations are

$$
 \mathcal F(X,y)=(W(X,y),0),\qquad X_t+W_x=0,\qquad y_t=0.
$$

Its Jacobian is block upper triangular, with diagonal blocks $A^{-1}$ and zero. Its eigenvalues are zero and two strictly positive distinct numbers.

Use the ordinary entropy pair

$$
 \mathcal H(X,y)=(3+b)e(v)+3g(u)+jQ(W)+5000 y^2,\qquad
 \mathcal Q(X,y)=B(W). \tag{3}
$$

At fixed $y$ the derivative of the right side defining $\mathcal H$ with respect to $W$ is $DB\, A$. Therefore $\mathcal H_X=DB$ and $D\mathcal Q=D\mathcal H\,D\mathcal F$, including the $y$ column.

For convexity the leading block of the Hessian is $D^2 B\,A^{-1}$. It is symmetric positive definite, since $S=D^2B=\operatorname{diag}(a,\phi')>0$ symmetrizes $A$, and $S^{1/2} A S^{-1/2}$ is symmetric with positive eigenvalues. To compute the scalar Schur complement, differentiate $\mathcal H_y$ along a curve with $\mathcal H_X$ fixed, i.e. $W$ fixed. Indeed the tangent in $X$ along that curve is $-\mathcal H_{XX}^{-1}\mathcal H_{Xy}$. The first derivative at fixed $X$ is

$$
 \mathcal H_y=b'(e+vp)-j' p\phi+10000y,
$$

using $DB\cdot f=2p\phi$. Differentiating this expression at fixed $W$ gives the Schur complement

$$
 10000+b''(e+vp)-j'' p\phi>10000-3(612+36\cdot35)>0
$$

by (1). This verifies positive definiteness on the entire state space.

## 4. Producing an entropy boundary at positive physical time

Put $A_0=\log 2$ and take
$$
 y_0={\bf 1}_{(0,1)},\qquad X_{1,0}=0,\qquad
 X_{2,0}(x)=
 \begin{cases}
 3A_0,&-1<x<-1/3,\\
 -3A_0,&-1/3<x<0,\\
 0,&\text{otherwise}.
 \end{cases} \tag{4}
$$

Suppose a bounded competitor exists on $0<t<2$. Its $y$ equals $y_0$ a.e. by the third weak equation with its initial term. The inverse $W$ is bounded there as well. In $x<0$ the first two equations are constant transports at speeds $1/4,1/3$ and give $X_1=0,\ X_2(t,x)=X_{2,0}(x-t/3)$. Indeed changing to the coordinates $x-\lambda t,t$ makes each component constant in time along almost every vertical segment back to the prescribed distributional initial trace. No characteristic enters from the right. In this region the entropy equality holds, since the two summands in (3) simply translate.

Near $x=0$ on its left the boundary values in the interval $1/2<t<3/2$ are consequently

$$
 W_*(t-1)=(0,A_0\operatorname{sgn}(t-1)),\qquad
 \mathcal Q=B(W_*).
$$

The values at one instant have no significance. Use tests supported near this segment and integrate the known left solution exactly. In the vector identity its integral on $x<0$ contributes $+\int W_*(t-1)\psi(t,0)\,dt$ for the first two equations. In the entropy inequality it contributes $+\int B(W_*)\psi(t,0)\,dt$. The interface lies strictly inside positive physical time. Both conclusions use only the explicit **left** state.

On $0<x<1$ one has $y=1$, $X=3W+f(W)$, $\mathcal H=3B(W)+Q(W)+5000$. Set

$$
 s=x,\qquad r=t-1-3x .
$$

In the weak integrals, $\partial_x=\partial_s-3\partial_r$ and $\partial_t=\partial_r$ on the transformed test. The Jacobian in absolute value is one and the constant 5000 integrates out. We obtain on $0<s<1/8,\ |r|<1/2$,

$$
 W_s+f(W)_r=0,\qquad B(W)_s+Q(W)_r\le0,\qquad W(0,r)=W_*(r), \tag{5}
$$

**with both initial integrals**, for the state and the entropy. More explicitly, the two integrals over $s>0$ of $W\psi_s+f\psi_r$ and $B\psi_s+Q\psi_r$ must be supplemented by $\int W_*\psi(0,r)\,dr$ and $\int B(W_*)\psi(0,r)\,dr$, respectively, giving zero and a nonnegative number for the respective tests. Such tests are obtained by pulling back smooth tests compactly supported in the displayed coordinate window including a small extension to $s<0$. They remain in $0<t<2$. This procedure assumes no right trace.

## 5. Constant comparisons determine the exterior

For a comparison $R=(V,U)$ put $P=\nabla B(R)$ and

$$
 D=B(W)-B(R)-P\cdot(W-R),\qquad
 Z=Q(W)-Q(R)-P\cdot(f(W)-f(R)).
$$

We have $D\ge0$ with equality only when $W=R$, and

$$
 |Z|=\tfrac12|(\nabla B(W)-P)^T M(\nabla B(W)-P)|\le D. \tag{6}
$$

Indeed for fixed $R$ the Hessian of $D$ in $W$ lies between zero and $I$. Taylor's upper bound on the nonnegative $D$ at $W-\nabla_W D$ gives $|\nabla_W D|^2/2\le D$.

For constant $R$, (5) gives $D_s+Z_r\le0$ with the initial relative entropy term. Consequently, at a.e. $s$, the integral of $D$ over an interval $I$ is bounded by its initial integral over $I+[-s,s]$ when the enlarged interval is inside the window. Test against a smooth cutoff on a backward cone of slope one with a terminal time cutoff. The lateral contribution is nonpositive by (6), and the terminal value follows at Lebesgue times. Equivalently use an increasing approximation of the step in $\ell+s-\sigma-|r-r_0|$ at intermediate time $\sigma$ for $I=(r_0-\ell,r_0+\ell)$. A countable dense set of intervals suffices.

Applying this on either side of zero with the corresponding initial constant gives

$$
 W(s,r)=W_*(r)\quad\text{for a.e. }(s,r)
 \text{ with }0<s<1/8,\quad s<|r|<1/3 . \tag{7}
$$

## 6. The singular comparison has bounded multipliers

Let $\xi=r/s$. Use $R=W_*(r)$ for $|\xi|\ge1/2$ and

$$
 V=\log((1-|\xi|)/|\xi|),\qquad
 U=\operatorname{sgn}(\xi)[-\log(1-|\xi|)]\qquad(0<|\xi|<1/2).
$$

It solves $R_s+f(R)_r=0$ away from the center and fan edges. In the fans $V\ge0$, $c(V)=|\xi|$, $\phi(U)=U$, $U_\xi=-\xi V_\xi$, and $p'(V)=-\xi^2$. The comparison is unbounded in $V$ but only the following three coefficients enter $D,Z$,

$$
 P=(-p(V),U),\qquad J=P\cdot R-B(R),\qquad K=P\cdot f(R)-Q(R)=p(V)U.
$$

All extend continuously through $\xi=0$ and are Lipschitz in $\xi$. In fact $p(V)=-\log(1-|\xi|)-|\xi|$ in the fans and $e(V)+Vp(V)\to0$. Also

$$
 0\le U_\xi\le2,\qquad |(P_1)_\xi|\le1,\qquad
 J_\xi=(P_1)_\xi V+U_\xi U,\qquad K_\xi=P_\xi\cdot f(R).
$$

The product in the first term of $J_\xi$ is bounded because $|(P_1)_\xi|\le2|\xi|$ there. The pieces match at both outer edges. Thus $D=B(W)-P\cdot W+J$ and $Z=Q(W)-P\cdot f(W)+K$ use locally Lipschitz coefficients on $s>0$. They are bounded for a bounded competitor. No differentiation of an unbounded comparison across its singular line is needed.

Testing (5) on strips separated from $s=0$ gives

$$
 D_s+Z_r\le -P_s\cdot(W-R)-P_r\cdot(f(W)-f(R)).
$$

This follows from the coefficient formulas and the a.e. identities $J_s=P_s\cdot R,\ K_r=P_r\cdot f(R)$, with no singular edge term. Lipschitz multipliers follow by smooth approximation with convergence of first derivatives in local $L^1$. Away from the center, $P_s=-Df(R)^TP_r$ a.e. by the equations and symmetry of $D^2B\,Df$. Therefore the upper bound in the fans is

$$
 (P_1)_r(\phi(u)-u)-U_r\,[p(v)-p(V)-p'(V)(v-V)]. \tag{8}
$$

It is zero in the outer constant regions.

## 7. Absorption of both modified tails and contradiction

Write $D=D_e+D_g$ for the two scalar relative potentials. On the fan, if $v\ge-N$, the pressure bracket in (8) is nonnegative by convexity on $[-N,\infty)$. For $v<-N$, monotonicity gives $p(v)\ge p(-N)$ and hence

$$
 p(V)+p'(V)(v-V)-p(v)\le c(V)^2(-N-v)\le\tfrac14(-N-v).
$$

But $D_e=\int_v^V(p(\ell)-p(V))\,d\ell\ge (N/4)(-N-v)$, since $p(-N)-p(0)\ge N/4$. Similarly $|\phi(u)-u|\le(|u|-N)_+$ and $D_g\ge(N-A_0)(|u|-N)_+$ by integration of the monotone $\phi$ on the excess part. These bounds and the two derivative bounds of Section 6 give

$$
 D_s+Z_r\le\frac1s\left(\frac2N D_e+\frac1{N-A_0}D_g\right)
 \le\frac1{16s}D . \tag{9}
$$

The constant strictly below one matters. Choose a fixed smooth cutoff in $|r|<1/3$ equal to one for $|r|\le1/4$. Its derivative meets only the zero-error region by (7), where $D=Z=0$. Denote the integral of $D$ against this cutoff by $I(s)$. Then

$$
 0\le I(s)\le C s,\qquad
 \frac{d}{ds}(s^{-1/16} I(s))\le0\qquad(0<s<1/8).
$$

The first estimate uses boundedness of the comparison coefficients and the competitor, and an error support of length at most $2s$. The second is distributional. A nonnegative nonincreasing representative with essential limit zero at zero vanishes. Thus $W=R$ a.e. near the center by strict convexity. This contradicts boundedness, since $V$ exceeds every finite bound on sets of positive two-dimensional measure.

All changes of variables were applied to weak integrals. The original initial datum was used only to solve linear transports, including the stationary equation. The only entropy boundary information came from an interior segment at positive time. This proves the theorem. $\square$
