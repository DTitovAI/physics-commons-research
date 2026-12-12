# Time-dependent examples outside the exponential approximation class

This is the application of [the comparison theorem](proof.md). We give fixed, genuinely three-dimensional initial data $f$ with finite kinetic energy but $f\notin L^{2+\epsilon}$ for **every** $\epsilon>0$. All the conclusions of that theorem hold on every finite time interval. The example also fails the approximation condition in equation (27) of [Lanthaler, Mishra and Parés-Pulido](https://arxiv.org/pdf/1909.06615) for every positive horizon.

## 1. Moving compact vortices

By [Gavrilov](https://arxiv.org/abs/1810.08020) choose a nonzero smooth, compactly supported stationary Euler velocity $V$ in the open unit ball in $\mathbb R^3$, normalized to $\|V\|_2=1$. Subtract the exterior constant from its pressure $\Pi$. Both may be taken zero near and outside the boundary. The velocity has mean zero by integration of $\operatorname{div}(x_i V)$. Moving compact steady flows on constant regions of a shear uses an established construction, see [Enciso, Peralta-Salas and Torres de Lizaur](https://arxiv.org/abs/2209.09812) and [Franzoi and Montalto](https://arxiv.org/abs/2312.10514) for finite and infinite superpositions.

Choose a smooth periodic mean-zero shear $U=S(x_3)e_1$ equal to $e_1$ on one open slab and $-e_1$ on another. For instance use two disjoint translates of the same bump with opposite signs and plateau widths $1/8$. Place successively smaller cells alternately in the two plateaus, in pairwise disjoint bands in $x_3$. Choose radii $r_j$ as below and reserve an interval of length $4r_j$ per cell centered at $z_j$. There is room since $4\sum r_j<1/8$. Write $c_j=S(z_j)$ and take centers $b_j(t)=(c_jt,0,z_j)$ modulo the torus. Use the periodic copy of
$$
 V_j(t,x)=e^{-s_j} r_j^{-3/2} V((x-b_j(t))/r_j).
$$
Then
$$
 a_j(t)=U+\sum_{k=1}^j V_k(t)
$$
solves unforced Euler exactly. Indeed $U\cdot\nabla V_k$ cancels the time derivative, $V_k\cdot\nabla U=0$, and distinct cells have disjoint supports. The pressure is the sum of the transported copies of $\Pi$ scaled by the squares of the velocity amplitudes. The infinite pressure sum converges in $C_tL^1$ since each term has norm $e^{-2s_k}\|\Pi\|_1$.

The resulting velocity has no common nonzero invariant spatial direction. In the interior of any reserved band, invariance would imply that a compact copy of $V$ has vanishing derivative in that direction, which is impossible. Nor does a single Galilean change make all cells stationary, since the two groups travel at different speeds.

## 2. Tuning the scales

Take $s_1=3$ and set
$$
 r_j=e^{-s_j^2},\qquad H_j=e^{-s_j}r_j^{-5/2},\qquad
 s_{j+1}=s_j+H_j/j,\qquad \delta_{j-1}=e^{-s_j}.
$$
In particular $s_j\ge j+2$ and $H_j/j\ge2$ by induction. These imply the asserted packing inequality and $4\delta_j\le\delta_{j-1}$. The $L^2$ norm of $V_j$ is $\delta_{j-1}$. Its gradient norm in $L^\infty$ is $H_j\|\nabla V\|_\infty$. Disjointness and monotonicity give (1) of [the proof](proof.md) with $L_j=C H_j$ for a fixed sufficiently large $C$. Indeed
$$
 \frac{\log(\delta_{j-1}/\delta_j)}{L_j}=\frac{1}{Cj}.
$$
Every term shrinks to zero while the sum diverges. This determines an inviscid limit independently of the viscosity sequence and the choice of Leray–Hopf solutions. In fact the limit is the infinite moving sum above.

For $p>2$, $\|V_j(t)\|_p^p=\|V\|_p^p \exp((3p/2-3)s_j^2-ps_j)$. These terms grow without bound. The smooth background cannot restore $L^p$. The smallness of the cells in kinetic energy is essential. This construction need not model a turbulent cascade.

## 3. Obstruction for every one-comparison exponential ball in (27)

For fixed $T>0$ that test asks for arbitrarily small
$$
 \|f-b(0)\|_2 \exp\big(T\sup_{0\le t<T}\|\nabla b(t)\|_\infty\big)
$$
over classical Euler trajectories $b$. We prove more at the initial time alone. For any smooth approximations $b_0\to f$ in $L^2$ and any fixed $T>0$,
$$
 \|f-b_0\|_2\exp(T\|\nabla b_0\|_\infty)\to\infty. \tag{3}
$$
The argument works for $C^1$ approximations as well.

Pair $b_0$ with $\psi_j=r_j^{-3/2} V((x-b_j(0))/r_j)$, supported in cell $j$, of norm one and mean zero. The constant background there drops out, so $\langle f,\psi_j\rangle=\delta_{j-1}$. If $\eta=\|f-b_0\|_2\le\delta_{j-1}/2$, subtraction of the center value yields
$$
 \delta_{j-1}/2\le |\langle b_0,\psi_j\rangle|
 \le C_V \|\nabla b_0\|_\infty r_j^{5/2}.
$$
Here $C_V=\int |y||V(y)|\,dy$ for the operator norm. Thus $\|\nabla b_0\|_\infty\ge c H_j$ with $c>0$ independent of $j$.

Choose $j$ so that $\delta_j/2<\eta\le\delta_{j-1}/2$. As $\eta\to0$, $j\to\infty$. Taking logs of the expression in (3) gives a lower bound
$$
 -\log 2-s_{j+1}+cTH_j
 = (cT-1/j)H_j-s_j-\log 2\longrightarrow+\infty.
$$
This proves (3) without restricting the approximations to truncated sums. It separates (1) from the indicated sufficient test. It does not rule out all other forms of relative-energy comparison, in particular tests using a time integral in place of the stated supremum.

The ingredient being compared here is the growth of the perturbation estimate. Failure of an exponential ball condition is not evidence of actual nonuniqueness.
