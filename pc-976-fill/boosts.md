# A sharp obstruction to choosing the observer by minimizing the reading

This section uses the full surface operator and the conventions of [the filling theorem](proof.md). The result holds on a fixed compact surface. It allows unbounded rapidity as the budget increases. The [previous asymptotic calibration](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/calibration.md) treats a sequence of large spheres at bounded rapidity.

## B1. Statement

Write $G_f=\exp(-f\Gamma/2)$ for a change of normal observer by smooth real rapidity $f$. It acts on both the domain and the spin index in the target of the connection. With the surface spin metric and tangent frame identification fixed,
$$
 \mathcal A_f G_f=G_f\mathcal A,\qquad F_f=G_f^{-1}FG_f^{-1}.
$$
The first identity follows by differentiating the boost, using $Z_f=Z+df$ and the boost of the two second forms. The second follows by anticommuting $\Gamma$ past $c_a$. These are measurement changes. A Lorentz coordinate change of a four-vector already constructed preserves its mass.

**Theorem B.** Fix smooth data, a nonempty finite family of spin structures and any fixed positive integer $m$. There is a single smooth function $h$ with zero area mean on each component and $\|h\|_\infty=1$, and a constant $C_m<\infty$ such that for every $L\ge0$ the first $m$ strictly positive eigenvalues of each $F_{Lh}$ are at most $C_m e^{-L}$. Either the family or $m$ may affect $h$ and $C_m$. The proof also gives the corresponding assertion for negative eigenvalues in modulus. There is no sign assumption on the second forms and no invertibility assumption.

Apply this to (5) on an induced lift, or to the spin-independent construction (U), under the energy hypothesis of [§2](proof.md). Use $X$ for the energy, the mass, or either of the two nonnegative readings. There is a constant $C_X$ depending on the initial data with
$$
 e^{-L}X(0)\ \le\
 \inf_{\|f\|_\infty\le L,\ \langle f\rangle=0} X(f)
 \ \le\ X(Lh)\ \le\ C_X e^{-L}.                                      \tag{B1}
$$
In particular the order is sharp whenever $X(0)>0$. No smooth observer realizes a zero infimum in that case. The same $h$ works for all the displayed quantities. The assertion concerns the unreduced measurement. A separate geometric choice of observer, or an a priori regularity or magnitude constraint, is a different optimization.

## B2. Two spatially separated outputs for one test field

Work on one small coordinate disk. Let $F_0=\sum c_a\partial_a$ be the principal operator frozen at its center in orthonormal coordinates and a smooth unitary frame with constant grading. Take a constant unit plus spinor $w$ on the model plane. Write $c_r=c_1\cos\theta+c_2\sin\theta$. Choose smooth real radial profiles as follows.

* $p=1$ up to radius 2 and $p=0$ from radius 3 onwards, decreasing between them.
* $q=0$ up to radius 1 and from radius 4 onwards. It is 1 throughout an open neighborhood of $[2,3]$.

Set $u=pw$, $v=-q c_r w/r$, and $\psi=u+v$. The term $v$ is zero near the origin. Direct differentiation, using $c_r^2=-I$ and $\sum c_a\partial_a(c_r/r)=0$ off the origin in two dimensions, gives
$$
 g=F_0\psi=(q'/r)w+p' c_r w .
$$
Its plus and minus components have disjoint closed supports. With ordinary Euclidean area,
$$
 \langle \psi,g\rangle
   =2\pi\int_0^\infty(p q'-q p')\,dr=4\pi.
$$
The last identity uses $\int q p'=-1$. Changing the sign of $v$ reverses the sign of the form. The separated supports are needed only for the **output**.

## B3. Exact support after accounting for curvature and zero modes

Take $N$ disjoint disks at fixed centers. In each chart use the preceding fields rescaled as $\psi_{i,r}(x)=\psi(x/r)$ and $g_{i,r}(x)=r^{-1}g(x/r)$, extended by zero. Here $r$ denotes the scale. All norms in this argument use unnormalized surface area. Smoothness of the principal coefficients and bounded lower terms give
$$
 \|\psi_{i,r}\|_2=O(r),\quad \|g_{i,r}\|_2=O(1),\quad
 \|F\psi_{i,r}-g_{i,r}\|_2=O(r),\qquad
 \langle\psi_{i,r},F\psi_{i,r}\rangle=4\pi r+O(r^2).
$$
Indeed the coefficient error is $O(r)$ against an $O(1/r)$ derivative on area $O(r^2)$. The density is $1+O(r)$ there. Choose identical support patterns in the local frames of every lift.

Let $B$ denote the bounded self-adjoint inverse of $F$ on $(\ker F)^\perp$, extended by zero on the kernel. For $g_c=\sum_i c_i g_{i,r}$ and $\psi_c$ defined with the same coefficients,
$$
 \langle g_c,Bg_c\rangle=4\pi r |c|^2+O(r^2)|c|^2 .
$$
To see the improved error, expand $g_c=F\psi_c+\delta$. The leading term is $\langle F\psi_c,\psi_c\rangle$ by $FBF=F$. Each cross term is bounded by $\|\delta\|\|\psi_c\|$ since $BF$ is an orthogonal projection on its domain. The last term is bounded by $\|B\|\|\delta\|^2$. No locality of $B$ is required. Fix a sufficiently small scale once, uniformly for the finite family.

Now impose $g_c\perp\ker F$, losing at most $\dim\ker F$ dimensions. For all remaining vectors, $F B g_c=g_c$ **exactly**. Choose $N\ge m+\max_\sigma\dim\ker F^\sigma$. This step prevents exponentially amplifying a residual tail in the next operation. The kernel constraints can be imposed separately for each lift.

## B4. Counting the new small levels

Choose $h=-1$ on the union of the plus output supports and $h=+1$ on the minus supports. Make it smooth with values in $[-1,1]$ and zero area mean. For instance interpolate with disjoint smooth cutoffs and compensate the integral on a fixed unused open set. The support disks can be chosen so small that the compensating coefficient has modulus less than one. Use zero on unused components.

Take $\phi=G_{Lh} B g_c$. Then
$$
 F_{Lh}\phi=G_{Lh}^{-1}g_c=e^{-L/2}g_c,\qquad
 \langle\phi,F_{Lh}\phi\rangle=\langle B g_c,g_c\rangle>0\quad(c\ne0).
$$
On this subspace of dimension at least $m$, the quotient $\|F_{Lh}\phi\|^2/\langle\phi,F_{Lh}\phi\rangle$ is at most $C_m e^{-L}$. If there were fewer than $m$ eigenvalues in $(0,C_m e^{-L}]$, a nonzero such $\phi$ could be chosen orthogonal to those eigenspaces. The spectral theorem would then give a strictly larger quotient, since $\lambda^2-t\lambda\ge0$ for $\lambda\le0$ and is strictly positive for $\lambda>t$, and the form on $\phi$ is positive. This proves the assertion. Using the sign-reversed model and $-F$ gives the negative branch with the same support pattern.

The zero eigenspace stays isomorphic under $G_f$. The strict and inclusive projection counts at zero are constant on the path $sf$, $0\le s\le1$, by local gaps and constant nullity. With $i_\sigma(0+)=i_\sigma(0)+\dim\ker F^\sigma$, it suffices to take
$$
 m=\max\{1,\ 2-\min_\sigma i_\sigma(0+)\}.
$$
Every positive indexed value in the first two slots is covered. Thus even the maximum across the spin family has the required upper bound. Taking residual caps can only lower that bound.

## B5. Lower control for every observer in the budget

For a nonzero positive eigenvalue branch $\lambda(s)$ of $F_{sf}$, differentiation gives, in the normalized eigenstate,
$$
 F_{sf}'=\tfrac12(f\Gamma F_{sf}+F_{sf}f\Gamma),
 \qquad |\lambda'|\le\|f\|_\infty\lambda .
$$
At a multiple eigenvalue, compress the derivative to its eigenspace. Its slopes obey the same bound. For justification, cut out the finite cluster by a resolvent circle, identify that cluster isometrically by the polar factor of the projection from the initial eigenspace and differentiate its finite Hermitian matrix. The derivative of the isometries cancels at a scalar matrix. Smooth dependence from $H^1$ to $L^2$ gives differentiability of the contour projection into $H^1$. Ordered levels are locally Lipschitz by the finite-dimensional variational principle. Integrating the logarithmic bound gives the factors $e^{\pm L}$, also through ties. A zero indexed value stays zero.

For $d_j$ use the test spaces $G_f W$ in the variational quotient, and the bounds $e^{-L/2}\le s_{\min}(G_f)\le\|G_f\|\le e^{L/2}$ on both spaces. This gives the same factors in both directions. In the spin maximum only an initially nonnegative maximizing branch is needed for the lower bound. The minima, average and geometric mean preserve the lower factor for nonnegative arguments. This proves (B1).

The construction requires large local changes of the normal observer. It does not change any prescribed filling, the intrinsic two-metric, or the surface in spacetime. The upper estimate is asymptotic in a rapidity budget, with no independent bound on gradients.
