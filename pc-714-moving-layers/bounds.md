# 2. Uniform analytic estimates for the moving profile

We prove solvability and uniform bounds for [equations (2)–(4)](frame.md), including their complexification. All implicit constants in this note are independent of $N$ and of the last occupied fast block. There is no positivity requirement on complex trial fields. Only real solutions will be pulled back to physical space.

## Norms and heat bounds

Write $d=1+|h|$, $T\le 1/16$, $\lambda=1/(4\sqrt T)$, $\rho(t)=2-2\lambda\sqrt t$ and $\sigma_{h,r}(t)=\sqrt d+\sqrt t\,r$. Let
$$
 W_{h,r}=e^{\rho(t)d}\sigma_{h,r}(t),\qquad
 g_{h,r}=\lambda d/\sqrt t+r^2 .
$$
The norm $X$ sums over $h,r$ the quantities
$$
 \sup_{0\le t\le T}W_{h,r}(t)|U(t)|_{h,r}+
 \int_0^T W_{h,r}(t)g_{h,r}(t)|U(t)|_{h,r}\,dt.
$$
Use block-continuous paths. A scalar or vector depending on $X$ alone has only $r=0$. The norm $Z$ on forcing sums $\int W_{h,r}|f|_{h,r}$. We use the same letters for norms on different finite component spaces. Endpoints at $t=0$ use continuity.

The heat equation with generator $\nu\Delta_0$ maps initial data and forcing to $X$ with bound
$$
 \|U\|_X\lesssim \sum_{h,r}e^{2d}\sqrt d |U(0)|_{h,r}+\|f\|_Z . \tag{6}
$$
For an impulse at $s$, the ratio $\sigma(t)/\sigma(s)$ is at most $1+\sqrt{t-s}\,r$. Absorb it into half of the heat decay. The remaining bound is a constant times
$e^{-2\lambda d(\sqrt t-\sqrt s)-c r^2(t-s)}$, with fixed $c>0$. Integrating this against $g$ costs a constant by differentiating the exponential. This also proves (6) for the time primitive giving $q$ at $r=0$.

## Product bounds

Multiplication by a slow coefficient $q$ followed or preceded by the cut is bounded on $Z$ by $C\|q\|_X$ since $\sigma_{h+j,r}\le 2\sqrt{1+|j|}\,\sigma_{h,r}$. The same estimate works with the instantaneous $W$ sum in place of $Z$. The blockwise order-zero factors from (4) therefore act boundedly on $Z$, uniformly when $\|q\|_X$ is in a sufficiently small ball. Their differences are Lipschitz in $\|\delta q\|_X$ by the inverse identity. We never require slow multiplication to commute with $S$.

Write the right side of the slope equation as $Q$ and denote the part of the velocity forcing after $\nu\Delta_0 V$ by $P$. The following bounds hold with $C$ absolute in a fixed sufficiently small slope ball:
$$
 \begin{aligned}
 \|Q\|_Z&\lesssim T (1+\|q\|_X)\|V\|_X,\\
 \|\Pi G\|_Z&\lesssim \sqrt T\,\|V\|_X^2,\\
 \|P\|_Z&\lesssim \|q\|_X\|V\|_X+\sqrt T\,\|V\|_X^2 . \tag{7}
 \end{aligned}
$$

For the first inequality use $d_{\rm out}\le d_1+d_2$ and $d_i\le(\sqrt T/\lambda)g_i$. Integrate the differentiated input and take the supremum of the other one. For the second inequality consider two input blocks with fast sizes $r_1,r_2$ and put $R_i=\max(1,r_i)$. Convolution into an output block $r$ costs at most
$C\min(\sqrt{R_1},\sqrt{R_2},\sqrt{\max(1,r)})$
times the input block norms by Young and Cauchy–Schwarz. The sum of these costs over possible outputs is $\lesssim\sqrt{\min(R_1,R_2)}$. Separated blocks give a bounded number of outputs, and comparable ones give a geometric sum. Also $\sigma_{\rm out}\lesssim\sigma_1+\sigma_2$.

* For $V\cdot\nabla V$ the cost divided by input weights is at most $C d_2 t^{-1/4}$ since $\sqrt{R_i}/\sigma_i\lesssim t^{-1/4}$. This is bounded by $C\sqrt T\,g_2$.
* For $A(V)\partial_\theta V$ both fast inputs are nonzero. The cost is bounded by
$$
 C\frac{d_1 r_2}{r_1}\sqrt{\min(r_1,r_2)}
   (\sigma_1^{-1}+\sigma_2^{-1})
 \lesssim \sqrt{d_1}r_2+d_1/\sqrt t
 \lesssim \sqrt T(g_1+g_2).
$$
The last step uses $g_1\ge d_1/(4T)$ and $g_1\ge\lambda d_1/\sqrt t$. This is where smoothing of the fast variable pays for one slow derivative in incompressibility.

For the last inequality of (7), on retained nonzero blocks $D^0/N$ and $D/N$ have cost $O(r)$, the difference costs $O(r\|q\|_X)$ in weighted convolution. In $\nu(\Delta_q-\Delta_0)$ move both factors of $r$ to the same velocity block, which is unchanged by slow products. This costs the $r^2$ part of $g$. The same reasoning handles the commutator in $C$ of (4), with the output cut applied before a constant-coefficient derivative. Both contributions in question are zero at $n=0$ after the indicated outer multipliers. Finally $\|\Pi(Q\cdot V)\|_Z\lesssim\|Q\|_Z\|V\|_X$ by the slow product bound with its time integral put on $Q$. Compose with the order-zero factors. All these bounds polarize, with both possible orders in $G$.

## Construction, analyticity and uniformity

For clarity choose a velocity radius $R$ larger than four times the free heat bound for data with (1) bounded by $4B$, plus one. On $\|V\|_X\le R,\ \|q\|_X\le a$ the fixed point map is the pair of integrals in (6), using (4) on the right. Bounds (6)–(7) and product differences give a Lipschitz matrix bounded entrywise by
$$
 \begin{pmatrix}
 C(a+\sqrt T R)& C(R+\sqrt T R^2)\\
 C T(1+a)& C T R
 \end{pmatrix}.
$$
Choose a large weight $H_0$ in $\|\delta V\|_X+H_0\|\delta q\|_X$ to make the upper-right entry divided by $H_0$ small. Choose $a$ small, then $T$ small depending on $B$. Equations (6)–(7) give a self-map and the matrix gives contraction. For real input conjugate symmetry is preserved. The iterates from zero for $(V,q)$ are holomorphic in a common complex data ball, using the Neumann series, so their locally uniform limit is holomorphic there. The constants can always be chosen for a larger fixed data ball by decreasing $T$ first. The slope remains a gradient by construction. Equation (2) defines $F$, with its spatial constant fixed by that equation.

At fixed $N$ the equations hold blockwise with an integrable time derivative. The initial trace follows from (6) by summing tails. In particular $V_t$ belongs to $Z$ since on each retained block $\nu\Delta_0$ costs at most $C(1+r^2)$. Constraints in (4) are justified per $n$ by finite-dimensional differentiation. No truncation in $n$ is required for this argument. The integral and block-supremum controls imply
$$
 \sum_{h,r} e^{3|h|/2}
 \left(\sup_t |V|_{h,r}+\int_0^T (1+r^2)|V|_{h,r}\,dt\right)
 \le C_B . \tag{8}
$$
The constants can be held fixed as $T$ is decreased. All estimates with the radius reduced, for instance to $1$, admit arbitrary fixed extra slow derivatives. These facts will control the physical error without pointwise regularity at time zero.
