# The range of the oscillations and a single differentiable entropy

**PC-2732 · Denis Titov, Independent researcher**

This supplement removes the $C^2$ hypothesis in [the one-entropy test](waves.md) when the iteration obeys the finite-sum error estimate (5.6) and the parameter inequalities of Section 5.5 in [Chen, Vasseur and Yu, arXiv:2407.02927v1](https://arxiv.org/pdf/2407.02927v1). We show that the state image of **every** open spacetime cylinder has interior. One can then zoom at a point of second differentiability of a given strictly convex entropy. This does not assume that the limiting solution has a derivative anywhere.

## 1. Steering two phases locally

Use the notation of waves.md. Write $F_k=F_0 r^{2k}$, $\varepsilon_k=\sqrt{F_k}$, $L_k$ for the frequency, $a_{k,i}$ here for the amplitude at the update **from** step $k$ **to** step $k+1$, and $d_{k,i}=E_{k,i}^{\delta_k}$. Work on a compact interior cylinder with a little extra margin. Constants are uniform there. Denote by $w_i$ the two smooth Riemann coordinates in the state chart, with $Dw_i r_j=0$ for $j\ne i$ and $|Dw_i r_i|$ bounded away from zero.

There are constants $c,C>0$ such that from any point $p_k$ and any two numbers $|s_i|\le c a_{k,i}(p_k)$ we can choose $p_{k+1}$ at distance at most $C L_k/L_{k+1}$ so that
$$
 w_i(u_{k+1}(p_{k+1}))=w_i(u_k(p_k))+s_i+O(F_k).
 \tag{1}
$$
To prove this, freeze all amplitudes, directions and bin weights at $p_k$ using the mollified background. Keep the oscillating factors. In each family the at most two active bin phases differ by the common beat angle $L_{k+1}t/L_k$ up to sign, with real weights of squared sum one. Choose time within one beat period so that this angle is $\pi/2$ modulo $2\pi$. Then **both** weighted complex sums have modulus one. A further shift in $(t,x)$ of size at most $C/L_{k+1}$ can prescribe the two central phases modulo $2\pi$, using one occupied bin per family. Indeed the two bin speeds are separated uniformly, so the two-by-two linear phase map has bounded inverse after scale division. The common smooth temporal phase changes negligibly and the beat angle changes by $O(1/L_k)$. Taking real parts therefore gives any two desired fractions in $[-1,1]$ up to $O(1/L_k)$. For a missing amplitude prescribe zero displacement, with arbitrary phase.

On this move, the frozen quantities change by at most a constant times
$$
 (\varepsilon_k^{-1} L_k+L_k^2)L_k/L_{k+1}
$$
by CVY (3.9), (5.3) and (5.15), also accounting for changes of active bins by their smooth weights. This is smaller than every fixed power of $\varepsilon_k$ by the frequency separation. The background mollification costs $O(\delta_k L_k)=O(F_k)$. The differentiated slow factors in (3.11) are negligible and (3.18) is $O(F_k)$ by the same estimates as in waves.md. Taylor expansion of the Riemann coordinates proves (1).

## 2. The two future amplitude budgets

One cannot assume the two cutoffs in CVY (4.1) are open together. In fact, **along any sequence of the moves just described**, for all sufficiently large $m$,
$$
 \sum_{k\ge m} a_{k,i}(p_k)\ge c_1 r^{3m/2}\qquad(i=1,2).
 \tag{2}
$$

Here are the constants used in this step. The error in the update (3.26), by the finite sum in (5.6) with the choice in Section 5.5, has absolute value at most
$$
 F_k C_0\sum_{j=0}^k\sqrt{F_j}
 = F_k\frac{\epsilon}{1-r}(1-r^{k+1})
 \le c_q(F_k-F_{k+1})(1-r^{k+1}).
$$
The last inequality is the upper constraint on $r^2$. The other subtracted term in (3.26) is at most $C a_{k,i}^2$. Mollify that update at the next radius and evaluate at $p_{k+1}$. Both $d_{k,i}$ and $a_{k,i}^2$ have gradients $O(L_k)$ by (5.3), (5.15). Replacing their arguments by $p_k$ costs $O(L_k^2/L_{k+1})$, since $\delta_{k+1}=O(1/L_{k+1})$. Consequently
$$
 d_{k+1,i}(p_{k+1})\ge d_{k,i}(p_k)
  - C a_{k,i}(p_k)^2
  - c_q(F_k-F_{k+1})(1-r^{k+1})-C L_k^2/L_{k+1}.
$$
Sum from $m$ to infinity. The starting value is at least $c_q F_m$ and the final limit is zero. Thus
$$
 C\sum_{k\ge m}a_{k,i}(p_k)^2
 \ge c_q(F_m-F_{m+1})r^{m+1}-C\sum_{k\ge m}L_k^2/L_{k+1}
 \ge c_2 r^{3m}.
$$
This proves (2). With strict slack in the scale inequality one can also use the infinite sum estimate and obtain a stronger bound proportional to $r^m$ in (2). Keeping the finite sum avoids needing slack.

Start at a point inside a prescribed open cylinder at a sufficiently late index $n$, so all allowed displacements remain inside a compact subcylinder. Choose a target in Riemann coordinates within $c c_1 r^{3n/2}/4$ of the current values in each component. At every update move towards the target in each component by the smaller of its current absolute error and $c a_{k,i}(p_k)$. By (1) each absolute error obeys
$$
 e_{k+1}\le (e_k-c a_{k,i}(p_k))_++C F_k .
$$
It tends to zero. Indeed if $e_k\le c a_{k,i}$ infinitely often this follows by summability of the remaining errors. Otherwise start just after the last such reset, say at $m$ with $e_m\le C F_{m-1}$, or at $n$ if there was none. The total available decrease in (2) exceeds this initial error plus $C\sum_{k\ge m}F_k$ for all sufficiently large start indices, a contradiction. The points converge and $u_k\to u$ uniformly. The entire target rectangle belongs to the image of the cylinder.

## 3. Positive quadratic form at a point of second differentiability

Let $\eta$ be any differentiable strictly convex entropy on the state ball. Its gradient is continuous by convexity. We give the argument even for strict convexity in the chord sense. Use local Riemann variables $w,z$, with state $U(w,z)$ and $U_{ij}=\sum_l\Gamma^l_{ij}U_l$. Put $g=D\eta(U)$. In distributional notation on this chart the measures
$$
 h_1=U_w\cdot \partial_w g,\qquad h_2=U_z\cdot\partial_z g
$$
are nonnegative by smooth convex approximation in the conserved variables. Their mixed entries coincide by commuting derivatives of $\eta(U)$, and vanish by commuting those of $q(U)$, since $Dq=D\eta Df$ and the eigenvalues differ. Thus
$$
 \partial_z h_1=\Gamma^1_{12} h_1-\Gamma^2_{11}h_2
$$
by the product rule applied to smooth coefficients and commuting the derivatives of $g$. Both transverse curvature coefficients are nonzero on the chart.

In fact $h_1,h_2$ locally dominate a positive constant times area. To see this for $h_1$, multiply by a positive smooth integrating factor $I$ removing its zeroth-order term in the last identity. Then $\partial_z(Ih_1)=J h_2$ where $J=-I\Gamma^2_{11}$ has a strict sign. On each fixed $w$ line the distribution $U_z\cdot \partial_z g$ in $z$ is a positive measure by convex approximation, and integration in $w$ recovers $h_2$. Also $U_w\cdot\partial_z g=0$ on **every** such line by testing in $z$ and using continuity in $w$. Every nonempty vertical interval has positive line measure, since otherwise both components of $\partial_z g$ would vanish on that interval. A strictly convex differentiable function cannot have equal gradients at two distinct points of a convex ball.

If $J>0$, fix a nonzero nonnegative smooth averaging density $\psi$ of integral one in a strip below a given interior subrectangle. On the subrectangle $Ih_1$ dominates
$$
 dw\,dz\ \int \Psi(s)\,J(w,s)\,dh_{2,w}(s)
$$
where $h_{2,w}$ is the line measure just described and $\Psi$ is any fixed nonzero smooth function between zero and one supported in the gap between the strip and the subrectangle. Indeed integrate the measure derivative from a starting height averaged with $\psi$. Its starting average is a nonnegative measure in $w$, and each intervening interval includes the gap. Formally, take the primitive of $J h_{2,w}$ in $z$, integrate in $w$ and subtract it from $Ih_1$. A distribution with zero $z$ derivative is a distribution in $w$ times $dz$, and averaging in the strip determines that constant. The displayed coefficient is positive and continuous in $w$ by integration by parts against $g$, hence has a positive minimum on the compact horizontal interval. For $J<0$ start above and integrate downwards. Exchange the families for $h_2$. In particular the entropy is locally uniformly convex on smaller balls, by the change of basis for its distributional Hessian (equivalently pass to the limit with smooth convex regularizations of the density).

By [Alexandrov's theorem, e.g. Azagra, Cappello and Hajłasz](https://arxiv.org/abs/2303.06265), choose a point $v$ of second differentiability in the open state image from Section 2. Its quadratic form $H$ is positive definite. We can avoid any fixed exceptional directions where $B_i$ is parallel to $r_i$, because nonzero curvature makes each such locus have empty interior and it is relatively closed. We choose the point in the genuinely nonlinear chart. The second-order expansion of a differentiable convex function implies
$$
 D\eta(v+h)=D\eta(v)+Hh+o(|h|).
$$
For instance sandwich directional derivatives at $v+h$ by forward and backward differences of length $\theta |h|$, let $h\to0$, then let $\theta\downarrow0$. Integrating the flux identity gives the corresponding quadratic expansion of $q-D\eta(v) f$ with Hessian $H Df(v)$. This matrix is symmetric by integrating its linear gradient expansion around arbitrarily small parallelograms. In particular $H$ has zero mixed entry in the eigenbasis.

## 4. Centre the zoom at this value

Fix an interior preimage $p$ of $v$. Infinitely often at least one amplitude at $p$ is bounded below by a fixed positive multiple of $\varepsilon_k$. Otherwise both are $o(\varepsilon_k)$ there. This remains true on the support of the next mollification at $p$ by (5.3). On that support the pointwise remainder calculation in Section 2 of waves.md gives $o(F_k)$, since all terms not containing small local amplitude factors have a vanishing frequency ratio or a quadratic mollification error. Thus $d_{k+1,i}(p)=d_{k,i}(p)+o(F_k)$, using $O(L_k\delta_{k+1})=o(F_k)$. Summing to infinity contradicts $d_{k,i}(p)\ge c_q F_k$.

Use these indices and the small beat adjustment in waves.md. Then $|v_k-v|=O(\varepsilon_k)$ by the uniform tail bound and $u^{[k]}-v=O(\varepsilon_k)$ on every compact zoom set. The quadratic expansions at $v$ and the gradient expansion there imply
$$
 \eta(u^{[k]})-\eta(v_k)-D\eta(v_k)(u^{[k]}-v_k)
 =\tfrac12\varepsilon_k^2 H[V_k,V_k]+o(\varepsilon_k^2).
$$
The flux after subtracting $q(v_k)+D\eta(v_k)(f(u^{[k]})-f(v_k))$ has the same expansion with matrix $H Df(v)$. All errors are uniform on compact zoom sets. Equation (5) of waves.md and its contradiction therefore hold unchanged for this single entropy. The argument applies separately to each limit obeying the stated iteration estimates and weak conservation. It uses no claim about the size of the separation of the two limits. $\square$
