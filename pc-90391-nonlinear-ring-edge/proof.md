# Nonlinear motion of a relaxing planetary ring edge

Denis Titov · Independent researcher · [PC-90391](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90391)

## Result

For the system, compactly supported initial perturbations and one-edge class in the question the proposed statement holds. For a sufficiently small fixed $H^6(2,3)$ data ball the solution is global, unique in the stated class, and
$$
 \lim_{t\to\infty}\sqrt t\,(X(t)-1)
 =-\frac{e^{-H_\infty}\sqrt{R_\infty}}{2\sqrt\pi}\int_2^3 a(x)\,dx.
$$
This includes pure flux perturbations. The proof uses a primitive over the actual fluid, a matched correction of quadratic order and time-weighted energy estimates. The two companion parts [profile](profile.md) and [energy](energy.md) are part of the proof.

I use the steady calculation, total flux variable and linear multiplier of [Zhang and Cui, Sections 3, 5 and 6](https://github.com/DelicateNorman/relaxing-ring-edge/blob/f7af57f7bd06633225fbc7a009b24cfce66966b6/proof.md). They already give the full linear asymptotic and its coefficient. The argument here works with the nonlinear equations, without using a linearized asymptotic as a nonlinear estimate.

## 1. Exact problem on a moving half-line

Write $U=x^{-4}$, $D=R-U^2$, $H=\int_1^x U/D$, $h=e^{-H}$ and $d=R_\infty$. Extend the exterior steady ODE a short way to the left of one, keeping $D>0$. To see the properties used below, set $A=R^2/2-U^2R$. Then $A(1)=0$, $D=\sqrt{U^4+2A}$ and $A'=U(U^2+D)$. This makes $A$ increasing to a positive finite limit on the right by integrability of $U$ and Gronwall. In particular $D$ has a uniform positive lower bound. The equations in $1/x$ are smooth at zero, giving $R-d,D-d,h-h_\infty=O(x^{-3})$ with each derivative gaining an inverse power. At one $R'=U(1+2U')R/D=-14$.

Put $W=j+U\rho$. The exact equation is
$$
 W_t+2U W_x+(1+U')W+(\rho^2/2-U^2\rho)_x=U\rho .
$$
Define
$$
 \eta(t,x)=\int_{X(t)}^x \rho(t,y)\,dy-\int_1^x R(y)\,dy,\qquad G(x)=-\int_1^x R .
$$
The jump condition $W_b=\dot X\rho_b$ gives $\eta_t=-W$ and $\eta_x=\rho-R$. In particular the tail is exactly $M=\int a$ at every finite time, by finite propagation. The primitive satisfies
$$
 {\cal L}\eta=(\eta_x^2/2)_x,\qquad
 {\cal L}=\partial_{tt}+2U\partial_{tx}+(1+U')\partial_t+T,
 \qquad T=-(D\partial_x)_x+U\partial_x=-h^{-1}\partial_x(hD\partial_x).
$$
Here the notation for $T$ means $Tf=-(Df_x)_x+Uf_x$. Initially $\eta=\int_1^x a$ and $\eta_t=-b-Ua$. At the boundary use $S(x,w)$ defined near $(1,0)$ by
$$
 w=-2S(U(x)-S)^2,\qquad S(x,0)=0,\qquad
 B(x,w)=2(U(x)-S(x,w))^2-R(x).
$$
The implicit derivative is nonzero. With $w=\eta_t$ the exact conditions are
$$
 \eta_b=G(X),\qquad \dot X=S(X,w_b),\qquad (\eta_x)_b=B(X,w_b).
$$
In particular $G'(1)=B_x(1,0)=-2,\ S_w(1,0)=-1/2,\ B_w(1,0)=2$. No derivatives of a solution extended through the vacuum are taken.

## 2. Local construction and continuation

Here are details of the characteristic argument justifying the energy calculation and uniqueness. On the right take the Riemann variables
$$
 Z_\pm=j\pm\tfrac23\rho^{3/2}.
$$
Their speeds are $U\pm\sqrt\rho$ and their right sides are $-(1+U')j\mp U'\rho^{3/2}$. In the coordinate $y=x-X(t)\ge0$ subtract $\dot X$ from both speeds. On the edge the speeds are $(1\pm\sqrt2)v$ and
$$
 Z_- =-(2+4\sqrt2/3)v^3,\qquad
 Z_+=-(2-4\sqrt2/3)v^3.
$$
Thus the outgoing trace fixes $v$ uniquely, the incoming trace is a fixed multiple of the outgoing one and the boundary ODE is $\dot X=U(X)-v$. All functions are smooth near the steady state, with one strictly positive and one strictly negative speed throughout in this neighborhood. Compatibility holds to every order since the initial perturbations vanish near the boundary.

For precision, local existence follows by the following iteration on a short slab. Use trial values of $Z_\pm,X$ with their initial values to freeze both speeds and sources, evaluating the speed subtraction by the boundary ODE on the trial traces. Integrate the outgoing equation from the data. Use its new trace to prescribe the incoming value and compute the new edge from the ODE. Integrate the incoming equation from the data or the boundary. For bounded first derivatives the difference of two such output outgoing fields in supremum norm is bounded by $C\Delta t$ times the input difference, by subtracting the scalar transport equations. The same applies to the incoming field since its boundary difference is controlled by the new outgoing difference, and to the edge by its ODE. This gives contraction at small slab length.

We detail the regularity bounds behind this construction. On differentiating in $y$ once, the outgoing derivative is bounded by its initial bound plus $C_B\Delta t$ on a ball of first derivatives bounded by $B$, using the integrated scalar equation and Gronwall. The incoming normal derivative at the boundary is obtained by using the equations on the time derivative of the trace relation. It is bounded by a fixed constant times one plus the outgoing derivative, since the incoming speed is separated from zero. Thus one can choose the derivative ball first and the slab length second. For higher finite orders start trial functions with the compatible time jets at the corner (for example smooth extensions of the initial time Taylor polynomial). These jets are preserved through the required order by the iteration. In the spatially differentiated transport equations of order $j\ge2$ the top derivatives of trial and new fields enter linearly with bounded coefficients once lower derivatives are bounded. At the boundary replace $j$ time derivatives of the trace relation using the two transport equations. The top spatial coefficients are the $j$th powers of the negative speeds, and all differentiated coefficients use at most $j-1$ derivatives, including the derivatives of the trial speed subtraction. Mixed derivatives of lower orders are bounded recursively by the transport equations. Consequently the outgoing top bound costs the initial bound plus $C\Delta t$ times one plus the trial and output top bounds. The incoming top bound adds only a bounded multiple of the new outgoing top bound and lower terms. This closes uniform bounds by induction at any fixed finite regularity needed here. Compactness one order down and the sup-norm contraction give a classical solution. These local arguments can equally be carried out on a large truncated strip up to its outgoing domains of dependence.

For continuation of the actual solution, bounded first derivatives, positive density, bounded fields and distance from characteristic degeneracy suffice in this neighborhood. Indeed for each higher derivative the same transport estimates give, on finite slabs, the initial and lower bounds plus a constant times the integral of the joint top norm. The incoming trace uses the outgoing bound just obtained, with no return at the same time into the outgoing trace. Gronwall bounds each order successively, so smooth compatible data cannot lose higher regularity first. With bounded speeds the far exterior remains the unperturbed steady solution by the domain of dependence in the original variable. Supremum comparisons also prove uniqueness against any solution of the question's class on a common short slab about the smooth solution. At time zero the positive branch forces $v=1$. At any later time of agreement, continuity up to the edge and finite propagation on bounded time intervals keep the competitor in the same neighborhood for a short continuation. This proves uniqueness throughout its lifespan without assuming smallness of a competitor in advance.

## 3. Global bound and mass selection

On a smooth interval use the [profile with a second-order trace correction](profile.md), and apply [the weighted energy argument](energy.md). Its bootstrap quantities initially are $O(\varepsilon)$ in norm for $\varepsilon=\|a\|_{H^6}+\|b\|_{H^6}$: derivatives through $\eta_{ttt}$ and $\eta_{ttx}$ follow from the equations with smooth bounded coefficients, and $\eta-Z$ has a square integrable tail of that size at time zero. The bootstrap yields
$$
 \sup_{t\ge0}\big(\|\eta-Z\|_2^2+\tau[A(\eta-Z)+A(\eta_t)+A(\eta_{tt})]\big)
 \le C\varepsilon^2,\qquad
 (\eta-Z)_b=o(\tau^{-1/2}).
$$
To justify the infinite interval, first use these uniform estimates up to a possible first exit. Equations (E2),(E3) and the trace formulas improve the small bounds on $X-1,\dot X,\eta_x,w,\eta_{xx},w_x,w_t$ as well. The original fields and their first derivatives therefore stay in the continuation region since $\rho=R+\eta_x$ and $j=-w-U\rho$. Choosing the data ball small excludes a first exit or finite breakdown. In particular $3/4<X<5/4$ and $v>0$. Setting the state to zero on the left imposes both required jump relations.

Finally $\xi=X-1=O(\varepsilon\tau^{-1/2})$. At $X$, the Taylor expansion of the profile and $G$ gives
$$
 -2\xi+O(\xi^2)=G(X)=Z(t,X)+o(\tau^{-1/2})
 =\frac{M\,d h_\infty}{\sqrt{\pi d\tau}}+o(\tau^{-1/2}).
$$
This gives the claimed coefficient and sign. If $M=0$ the whole comparison profile vanishes, regardless of the initial flux. The same integrability proof then yields zero limit without dividing by $M$.
