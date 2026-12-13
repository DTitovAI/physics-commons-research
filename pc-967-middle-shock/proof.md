# Delayed blowup of spatial variation at one middle shock

## 1. Result and scope

**Theorem.** There is a polynomial three-component flux on a convex open state region with uniform strict hyperbolicity, genuine nonlinearity of all three families and quadratic strictly convex entropy. It has a bounded distributional solution continuous in local spatial $L^1$ with a single initial Riemann jump. On $0\le t<1$ it is smooth off one stationary shock. This shock is strictly Lax, strictly Liu admissible and strictly entropy dissipative. At each $T<1$ spatial variation is bounded uniformly on $[0,T]$, but it tends to infinity as $t\uparrow1$. The solution takes values in a compact subset of the region, has an $L^1_{\rm loc}$ trace of infinite variation at time one, and admits a bounded entropy continuation thereafter.

This gives a proposed affirmative answer to the existential question in [PC-967](https://openrsi.foundation/openrsi-physics/#commons/p/PC-967). It is **not** a construction for the isentropic two-field p-system of the narrower formal milestone. The example uses a large middle shock. It makes no claim about a small-variation semigroup, vanishing-viscosity selection, or stability under perturbations of the flux.

In the first example the outgoing vectors at the shock are parallel. [A second polynomial construction](isolated.md) gives a nonzero one-dimensional Lopatinski determinant at every precritical time, with a vanishing limit. It separates pointwise invertibility from a uniform lower bound.

## 2. A flux that turns the outer families

Let $U=(v,y,z)$, $p=(y,z)$, $M=4$, $r=(1-v)/2$, and set

$$
 S(v)=6r^5-15r^4+10r^3,\qquad
 a=(1-S,-S),\qquad b=(S,1-S).
$$

The vectors are orthogonal with common squared length $d^2=(1-S)^2+S^2\ge1/2$. Put $\xi=a\cdot p$, $\zeta=b\cdot p$ and

$$
 \Phi(U)=v^3/6+M(\zeta^2-\xi^2)/2+(\xi^3+\zeta^3)/6,\qquad
 F=\nabla\Phi,\quad \eta(U)=|U|^2/2,\quad q(U)=U\cdot F(U)-\Phi(U).
$$

Symmetry gives $Dq=D\eta\,DF$. At $(v,0,0)$ the eigenvalues of $DF=D^2\Phi$ are $-M d^2,v,M d^2$ in increasing order for $|v|\le5/4$. The corresponding unit vectors are $(0,a/d)$, $e_v$, $(0,b/d)$. For a normalized simple eigenvector $r_i$, differentiation of its eigenvalue equation gives
$D\lambda_i\,r_i=D^3\Phi[r_i,r_i,r_i]$. On the axis these three values are $d^3,1,d^3$, all bounded away from zero. The axes in this calculation depend smoothly on $v$. Projecting them onto the perturbed one-dimensional eigenspaces and normalizing gives continuous orientations on a sufficiently narrow tube. By compactness, for some $\rho>0$ the open convex region

$$
 \Omega=\{ |v|<5/4,\ |p|<\rho\}
$$

has the stated strict gaps and genuine nonlinearity uniformly. Shrink $\rho$ whenever needed. This uses connected states all the way across the shock.

Since $S(1)=0$, $S(-1)=1$ and $S'=S''=0$ at both endpoints, the fluxes on the end planes are exactly

$$
 F(1,y,z)=(1/2,-My+y^2/2,Mz+z^2/2),\qquad
 F(-1,y,z)=(1/2,My+y^2/2,-Mz-z^2/2).
$$

In particular $v$ decouples to first order there and the middle eigenvalue equals $v$.

## 3. An admissible shock for every small trace

Set $L_h=(1,h,0)$ and $R_h=(-1,-h,0)$. Here $h$ is a scalar trace. Both fluxes equal $(1/2,-Mh+h^2/2,0)$. The stationary Rankine–Hugoniot discontinuity is strict Lax of family two: the first speeds are negative, the third positive, and the middle speed drops from $1$ to $-1$. Also

$$
 q(R_h)-q(L_h)=-2/3+Mh^2-2h^3/3<0
$$

for small $|h|$. This is a strict entropy inequality for either sign of $h$.

### Liu test along the full branch

End speeds alone would be insufficient for such a large shock. With $L=L_h$ fixed, seek $X=L+(v-1)Z$, $Z=(1,P)$, $P\in\mathbb R^2$. Use the divided Hugoniot equation, including the zero-strength endpoint,

$$
 \mathcal H(v,h,P,\sigma)=
 \int_0^1 DF(L+\tau(v-1)Z)Z\,d\tau-\sigma Z=0 .
$$

At $h=0$ it has the branch $P=0,\ \sigma=(v+1)/2$ for all $-1\le v\le1$. At the branch its derivative in $(P,\sigma)$ sends $(\dot P,\dot\sigma)$ to

$$
 \big(-\dot\sigma,\ (B(v)-\sigma I)\dot P\big),\qquad
 B(v)=M(bb^\top-aa^\top).
$$

Indeed differentiation in $P$ gives $(DF(X)-\sigma I)(0,\dot P)$ by the fundamental theorem of calculus, including at $v=1$ by continuity. The inverse is uniformly bounded as the outer speeds have magnitudes at least two. The implicit function theorem in a neighborhood of this compact graph gives a smooth branch, uniformly close in $C^1$ as $h\to0$. Local graphs agree by local uniqueness on a finite overlapping cover, after decreasing the allowed $|h|$. All intermediate states stay inside $\Omega$.

At $v=1$ the branch gives $P=0,\sigma=1$. At $v=-1$ it gives $P=(h,0),\sigma=0$ by the exact flux equality and uniqueness near the reference graph. Uniform closeness permits
$1/4<\partial_v\sigma<2/3$ and $\partial_v\lambda_2(X)>3/4$. Traveling from $1$ down to $-1$ the speed is strictly decreasing, so every shorter shock from the same left state has strictly larger speed. This proves Liu admissibility. The intermediate shocks are also strict Lax, by integrating the two derivative bounds from $v=1$. The coordinate $v$ is regular everywhere on this curve. Even chord length $(1-v)|Z|$ strictly increases in the forward direction by $C^1$ closeness. If the opposite-end description is used, fix $R_h$, divide by $v+1$ and start from $\sigma=(v-1)/2$ at $h=0$. The same inverse and derivative bounds give increasing speed from $-1$ to $1$, ending at zero. A shorter branch with that fixed right state has smaller speed.

For any smooth convex entropy pair $(E,Q)$ the derivative of
$Q(X)-Q(L)-\sigma(E(X)-E(L))$ along the forward branch is
$\sigma'[E(L)-E(X)-DE(X)(L-X)]$, by differentiating Rankine–Hugoniot. This is nonpositive, and the expression starts at zero. The explicit quadratic dissipation above already suffices.

## 4. Emitting a smooth profile on each side

Choose a smooth cutoff $\chi$ on the real line, zero for $s\le1$ and one for $s\ge2$, $0\le\chi\le1$. Set

$$
 s=-\log(1-t),\qquad g(t)=\varepsilon\chi(s)\frac{\sin s}{1+s},
 \qquad 0\le t<1.
$$

Then $|g|\le\varepsilon$, $g(t)\to0$, and $(1-t)|g'(t)|\le C\varepsilon$ for a cutoff-dependent constant. Fix one positive $\varepsilon$ so small that the preceding shock tests hold, all states lie in $|p|\le\rho/2$, and $M-(C+1)\varepsilon>0$.

For $x<0$ put $U=(1,Y(t,x),0)$. Take $Y=0$ for $x\le-Mt$. For $-Mt<x<0$ define $Y=g(\tau)$ by

$$
 x=(-M+g(\tau))(t-\tau),\qquad 0<\tau<t .
$$

For fixed $t$ the right side increases strictly from $-Mt$ to zero since its derivative in $\tau$ is
$M-g(\tau)+(t-\tau)g'(\tau)\ge M-(C+1)\varepsilon$. The profile matches smoothly to zero and satisfies $Y_t+(-M+Y)Y_x=0$ by its straight characteristics. For $x>0$ put $U=(-1,-Y(t,-x),0)$. The reflected component solves the scalar equation with speed $M+y$. The end-plane formulas prove all three conservation laws on each side.

The traces at zero are $L_{g(t)}$ and $R_{g(t)}$. Section 3 therefore gives the distributional laws and entropy inequality by integration on the half planes. No other jump is present before time one. At $t=0$ the initial data are the two constant states $L_0,R_0$. The solution is locally $L^1$ continuous by the formulas and bounded convergence. In particular, the same data also admit the stationary solution obtained with $g\equiv0$. The entropy and shock conditions in this problem do not specify a unique solution at this large discontinuity.

## 5. Exact variation and terminal trace

The change of variable between $\tau$ and $x$ is increasing. Thus, with Euclidean vector variation,

$$
 {\rm TV}\ U(t)=2\int_0^t|g'(\tau)|\,d\tau+2\sqrt{1+g(t)^2}.
$$

For $s\ge2$ the integrand after changing variables to $s$ is $\varepsilon|\cos s|/(1+s)$ up to an absolutely integrable error bounded by $\varepsilon/(1+s)^2$. The periodic function $|\cos s|-2/\pi$ has a bounded primitive, so integration by parts gives

$$
 {\rm TV}\ U(t)=\frac{4\varepsilon}{\pi}\log(1+|\log(1-t)|)+O(1).
$$

It is bounded on every closed subcritical interval. At $t=1$ the same increasing characteristic map has a continuous extension at $\tau=1$. Use this map for the terminal profile, with $g(1)=0$. For each fixed $x\ne0$ the earlier profiles converge to it. Dominated convergence gives the local $L^1$ trace, and variation on successively longer parameter intervals shows that the terminal profile itself has infinite variation. The shock still has traces $L_0,R_0$.

## 6. Optional continuation

Extend the terminal left scalar profile by zero to $x\ge0$ and evolve on the line by the scalar entropy semigroup for $-My+y^2/2$. Use this solution on the left and its negative reflection on the right. The scalar maximum principle keeps $|y|\le\varepsilon$. All wave speeds are in $[-M-\varepsilon,-M+\varepsilon]$, so the scalar solution vanishes to the right of $(-M+\varepsilon)(t-1)$, leaving the stationary $L_0,R_0$ shock at the interface. Local $L^1$ continuity at the splice eliminates a time-slice source in both the conservation and entropy laws. For the latter one can first integrate up to $1-\alpha$ and from $1+\alpha$, then pass to the limit using the traces. The entropy is quadratic on each scalar line up to a constant. The scalar entropy inequalities therefore suffice on either side.

For $t>1$ the scalar Oleinik one-sided estimate and finite propagation give finite variation on each time slice. Its compressive jumps are along the straight first-family Hugoniot line on the left or the straight third-family line on the right. For either scalar quadratic, shock speed is the arithmetic mean of endpoint characteristic speeds, strictly decreasing with compression at fixed left state. These shocks are Liu admissible. This continuation uses only the classical scalar entropy theory, not a large-data system existence theorem.
