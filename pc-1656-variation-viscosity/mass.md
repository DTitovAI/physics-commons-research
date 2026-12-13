# A nonlinear family with overlapping waves and a sharp stability cost

This gives an exactly solvable family in [PC-1656](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1656), with a converse at the boundary of entropy coercivity. The device is an inverse mass coordinate. We use the matrices $A,B,H,R$ of [the main proof](proof.md).

## 1. Statement and scope

Put $c=3$, $0\le\theta\le1$, $D=B+\theta I$. On states $U=(\rho,m)$ near $(1,0)$, $\rho>0$, $m\in\mathbb R^2$, put $v=m/\rho$ and
$$
 F(U)=\binom{c(\rho-1)}{cm+(A-cI)v},\qquad
 \mathcal B_\theta(U)=\rho^{-2}
 \begin{pmatrix}1&0\\ (I-D)v&D\end{pmatrix}. \tag{21}
$$
Study $U_t+F(U)_x=\epsilon(\mathcal B_\theta(U)U_x)_x$. The flux is fixed throughout. The diffusion is state-dependent, noncommuting, and generally nonsymmetric in these conservative variables. Its symmetric part is uniformly positive on a fixed neighborhood for all $\theta$, by continuity at $(1,0)$. All three characteristic speeds are distinct. In variables $(\rho,v)$ the hyperbolic part is diagonalizable with speeds $c$ and $c+(a-c)/\rho$ for $a=0,1$. Each field is linearly degenerate. Noncommutation follows at $(1,0)$ from $[A,B]\ne0$. A strictly convex entropy is
$$
 E=\rho\,[(1/\rho-1)^2+v^THv]/2.
$$
Its Hessian on a direction $(r,h)$ is $\rho^{-3}r^2+\rho^{-1}(h-vr)^TH(h-vr)$. The entropy flux is $cE+v^TH(A-cI)v/2$. The viscous form is
$$
 (r,h)^T E''\mathcal B_\theta(r,h)
 =\rho^{-5}r^2+\rho^{-3}(h-vr)^T H D(h-vr)
$$
with $HD$ understood in the quadratic form. It is strictly positive for $\theta>0$ and semidefinite at zero.

For a fixed sufficiently small BV neighborhood of $(1,0)$ the following conclusions hold.

* For every fixed $\theta>0$ the viscous solutions are uniformly BV in $t,\epsilon$, and uniformly $L^1$-Lipschitz on the data set with constants allowed to depend on $\theta$. The best uniform variation factor is comparable to $\theta^{-1/4}$ as $\theta\downarrow0$.
* For $\theta=0$ even one fixed arbitrarily small step in density and a co-located jump in the other fields give variation of order $\epsilon^{-1/8}$ at $t=1$.
* For all $\theta\in[0,1]$, including a choice varying with $\epsilon$, the same inviscid limit holds. It is the mass-coordinate transport semigroup given below. On this data set the $L^1$ error is at most $C\sqrt{\epsilon t}\,{\rm TV}(U_0)$ uniformly in $\theta$. It is the difference of states that is integrable if the far fields are nonzero.

The nonlinear equations have a linear representation. There is no assertion about genuinely nonlinear shock interactions in general. If one requires symmetric physical viscosity, the symmetric counterexamples in the main proof apply separately.

## 2. Exact coordinates

Define $Y_0(x)=\int_0^x\rho_0(s)\,ds$ with inverse $X_0$. In the label $y$ start from $w_0=X_0'=1/\rho_0(X_0)$ and $v_0(y)=m_0(X_0(y))/\rho_0(X_0(y))$. Write $K_\tau$ for the scalar heat kernel with Fourier symbol $e^{-\tau k^2}$. Set
$$
 X(t,y)=ct+(K_{\epsilon t}*X_0)(y-ct),\quad
 w=X_y,\quad v_t+A v_y=\epsilon D v_{yy}.
$$
In physical coordinates set $U(t,X(t,y))=(1/w,v/w)$. The bounds on $w_0$ persist by positivity. The map $X$ is globally bi-Lipschitz in its space variable and
$X_t=c(1-w)+\epsilon w_y$.
For $t>0$ this is an ordinary change of variables. Mass has flux $\rho X_t=c(\rho-1)-\epsilon \rho_x/\rho^2$. The other two densities have total flux $mX_t+Av-\epsilon Dv_y$, which equals the lower flux in (21) minus its stated viscous contribution since
$w_y=-\rho_x/\rho^3$ and $v_y=(m_x-v\rho_x)/\rho^2$. This proves the equations. The same identities in reverse determine the solution among smooth positive-density evolutions with this mass normalization and the given initial trace. More explicitly the inverse coordinate obeys $Y_x=\rho,\ Y_t=-c(\rho-1)+\epsilon\rho_x/\rho^2$ by the first equation, up to the choice of origin. The arbitrary constant in the label cancels on returning to physical space. The formulas give the initial trace by the approximate identity property (or the bounds below).

At zero viscosity the same formulas use translations in the three characteristic coordinates. Change of variables in the weak integral, using $X_t=c(1-w)$ almost everywhere, verifies the conservation laws. This is a semigroup since restarting amounts to translation of the mass origin. For step data each jump travels on a contact: the $w$ field moves at label speed $c$ and has physical speed $c$, while a $v$ jump of label speed $a$ has physical speed $c+(a-c)/\rho$. Such jumps satisfy the entropy equality by the flux formula or integration along the linearly degenerate fields. Approximation by steps extends this assertion to the indicated BV data. The construction also identifies the limit without any BV compactness of the viscous approximations at $\theta=0$.


## 3. Two competing cutoffs

We supply details on amplitudes, since growth of TV by itself does not keep (21) in its stated neighborhood.

First the primitive of each entry of the $\theta=0$ unit-viscosity kernel $G_T$ is uniformly bounded in $T$ and space. For small $T$ this follows from the $L^1$ bound in the main proof. For $T\ge1$, high frequencies and the fast branch have bounded kernel $L^1$ norms. Near zero remove the $O(k)$ part of the slow projection: division by $ik$ now gives an integrable symbol with uniformly bounded Fourier $L^1$ norm, hence a bounded primitive. For the constant projection and slow exponential use the principal value primitive plus its constant half-mass. On $|k|\lesssim T^{-1/3}$ replace the slow exponential by $1$ with a smooth even rescaled cutoff. The error divided by $k$ has integral $O(1)$ by $|e^{T\lambda_0}-1|\le CT |k|^3$. The remaining cutoff primitive is bounded by scaling. On each sign of a dyadic band $|k|\asymp b\gtrsim T^{-1/3}$ in the small fixed neighborhood, put $k=by$. The phase including the space translation has curvature $\gtrsim Tb^3$. After division by $k$ and change of variable the amplitude and its first derivative have bounded integrals and bounded supremum, from $(1+Tb^4)e^{-c_0Tb^4}$. Van der Corput gives $O((Tb^3)^{-1/2})$ per band, summable uniformly. This proves the primitive bound. Integrating against the derivative measure and adding the left far-field value bounds the amplitude by $C(\|v_0\|_\infty+{\rm TV}(v_0))$. Passing to $\theta>0$ adds the scalar convolution $K_{\theta T}$ at unit viscosity. Thus all solutions stay in a fixed small neighborhood for sufficiently small initial amplitude and variation, independently of $t,\epsilon,\theta$.

For $T=t/\epsilon\ge1$ set
$$
 b=\min(T^{-1/4},(\theta T)^{-1/2}),\qquad
 L=Tb^3
$$
with the second cutoff infinite at $\theta=0$. Then the $L^1$ norm of the unit-viscosity matrix kernel with $D$ is bounded above and below by fixed positive multiples of $1+\sqrt L$. Indeed the slow branch has phase unchanged and decay $e^{-c_0 T k^4-\theta T k^2}$. Rescale by $k=by$. The two decay coefficients $Tb^4,\theta Tb^2$ are bounded by one, with at least one equal to one. The rescaled multiplier is bounded in $L^2$ and its first derivative by $C(1+L)$ in $L^2$. The Fourier inequality of the main proof yields the upper bound. The other terms are uniformly bounded by heat convolution. For $L$ large the same filtered jump proof on $1<y<2$ has curvature comparable to $L$, an amplitude bounded below on an interior subinterval, and uniformly bounded first derivatives of the amplitude. For two opposite jumps at label distance one and $t=1$ the translation frequency is $Tb$, tending to infinity when $L$ grows. An integration by parts controls the $L^2$ cross term uniformly by $C/(Tb)$. This gives the lower factor $\sqrt L$ on a fixed step. For the kernel alone the same proof uses one jump, and its total mass gives a constant lower bound for bounded $L$.

For fixed $\theta>0$ the peak occurs in order at $T=\theta^{-2}$, since $\sqrt L=\min(T^{1/8},\theta^{-3/4}T^{-1/4})$. In fact $\theta L^2=(Tb^4)(\theta T b^2)\le1$ with equality at that crossover. The norm factor is the square root of $L$, so its peak order is $\theta^{-1/4}$. Choose once and for all $w_0(y)=1+\delta{\bf1}_{[0,1]}(y)$ and $v_0(y)=\delta e_1{\bf1}_{[0,1]}(y)$ for the lower bounds. The initial physical profile is independent of $\theta,\epsilon$. Monotone reparametrization preserves variation. The maps $(w,v)\leftrightarrow(\rho,m)$ are uniformly bi-Lipschitz on this neighborhood. These facts and scalar heat contraction transfer both bounds to (21).

## 4. Stability and the error of the limit

We use the elementary inequality
$$
 \int |g(J_1(x))-g(J_2(x))|\,dx
 \le C\,{\rm TV}(g)\,\|J_1-J_2\|_\infty .
$$
Here both increasing maps have a fixed positive lower slope. Integrate the derivative measure of $g$ on the interval between the two arguments, then switch the order. For each fixed label the admissible set of $x$ has length at most twice the supremum displacement divided by the lower slope.

For two initial profiles differing by $h$ in $L^1$, the initial $Y$ maps differ by at most $h$ in supremum, and the $X$ maps by at most $Ch$. The latter bound persists by their heat formula, and inversion gives the bound for $Y(t)$. The initial label fields differ in $L^1$ by at most $Ch$ by the displayed inequality and the initial BV bounds. For fixed positive $\theta$ their later difference is bounded by $C(1+\theta^{-1/4})h$ by convolution, and the variation needed to map back obeys the same factor times the initial variation. This proves the uniform Lipschitz estimate for fixed $\theta>0$. The inviscid translation formulas give the analogous estimate with no loss.

To compare viscous with inviscid use the variation of the **inviscid** label fields in the displacement term. The map displacement is at most $C\sqrt{\epsilon t}$ by the first moment of the scalar heat kernel and Lipschitz continuity of $X_0$. The $w$ error is at most $C\sqrt{\epsilon t}\,{\rm TV}(w_0)$. For $v$ at $\theta=0$, Section 4 of the main proof gives $C\sqrt{\epsilon t}\,{\rm TV}(v_0)$ for $T\ge1$ in both directions since $T^{3/8}\le\sqrt T$. For $T<1$ the multiplier in $\kappa=k\sqrt T$ has a uniformly bounded inverse-transform first absolute moment in this rescaled space. Indeed use the Gaussian bounds in the main proof and differentiate twice by Duhamel to bound the rescaled multiplier and its first two derivatives in $L^2$. Cauchy–Schwarz with weight $(1+X^2)^{-1}$ controls the first moment. The dimensionless translation distances are $O(T)\le O(\sqrt T)$, proving the same error bound after restoring units. Extra scalar heat convolution at $\theta>0$ contracts the difference and moves the inviscid field by at most $C\sqrt{\theta\epsilon t}\,{\rm TV}(v_0)$. Returning to physical variables proves the claimed error uniformly, including along sequences for which the variation diverges.

