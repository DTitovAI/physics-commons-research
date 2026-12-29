# Why a trace-based observer survives the cylindrical test

Companion to the [cylindrical selection theorem](cylinder.md), with the hypotheses of the [main text](proof.md) and [observer construction](observers.md). The sign and large-sphere statements below are deductions from the theorems in this submission. The cylinder calculation needs only Fourier blocks.

## 1. Selection without prescribing the numerical cylinder reference

Fix the [observer functional (O2)](observers.md) including the coefficients of the connection and trace terms with a nonnegative **continuous** boost-invariant coefficient $u(x,y,s_+,s_-)$, $s_+=|X_0|^2,\ s_-=|Y_0|^2$. Require the following.

* On the vacuum cylinders with the axial spin choice in the [test](cylinder.md), the mass per proper axial length is independent of the closing period at fixed lifted geometry.
* On the smooth large-sphere cuts covered by the asymptotic result of the main text, recover the timelike Bondi mass, including cuts with a nonzero limiting incoming shear and bounded total boost.

Then $u=0$ throughout the positive sector $x,y>0$. Indeed period independence and continuity at the origin already give a constant $c\ge0$ on this sector. For $c>0$ use the [earlier cut test](examples.md) with $x=1,\ y=1-2M/r,\ M>0,\ Z=0,\ X_0=0,\ Y_0=-N$ and smooth nonzero trace-free news data $N$. The positive coefficients in (O3) stay uniformly positive, and the boost converges smoothly by uniqueness and invertibility of the limiting equation
$$
 \Delta f=\sinh(2f)-(c/4)|N|^2 e^{-2f}.
$$
This limit cannot vanish identically. The [asymptotic Gram formula (O7)–(O8)](calibration.md) gives a mass ratio $1/\sqrt{\det D_f}<1$. For completeness the Hermitian matrix $D_f$ is the angular average of $\cosh f\,I-\sinh f\,\xi\cdot\sigma$, each of determinant one. Strict concavity of log determinant forces equality only for an almost everywhere constant matrix, which requires $f=0$ since $\xi$ varies. This contradicts the second requirement. The argument uses the metric falloff class in §6 of [the main text](proof.md). The explicit test cut is not claimed to be a globally evolved vacuum construction. If an end is required to satisfy additional field equations, the same obstruction applies whenever the displayed leading data with nonzero $N$ and timelike total momentum are realized.

Conversely the zero choice passes both tests. Already on all polarized cylinders it reproduces the calibrated density without imposing its value in advance. These two requirements determine the shear coefficient in a fixed functional on a specified sector. They do not determine the whole functional, a spinorial prescription, or every extension through trapped regions.

## 2. Continuous data even when the optimal observer diverges

Use $u=0$ globally as the simplest continuation. Only the traces $x,y$ and the normal connection $Z$ enter the signed surface operator. Define the **reduced data** to be these three fields in the minimizing frame, or their limit. No assertion about convergence of the shear tensors is needed or made.

First take the mean-zero solution of $\Delta h=-\operatorname{div} Z$ and form $(e^h x,e^{-h} y,Z+dh)$. Call these $x_0,y_0,Z_c$. Any other starting frame gives the same $Z_c$ and changes the traces by reciprocal positive constants. Work on each connected component.

When neither trace vanishes identically, set
$$
 C_0=\tfrac12\log(\|y_0\|_2/\|x_0\|_2),\qquad
 x_c=e^{C_0}x_0,\qquad y_c=e^{-C_0}y_0 .
$$
Both norms now equal $\sqrt{\|x_0\|_2\|y_0\|_2}$. Take $a=x_c^2/2,\ b=y_c^2/2$ and solve
$$
 \Delta v=a e^{2v}-b e^{-2v}.
$$
Use the metric scaled to component area $4\pi$ for the divergence, Laplacian and norms in this reduction. As in [O2](observers.md), if $\Delta d=a-b$ with zero mean, then $d\pm\|d\|_\infty$ are ordered upper and lower barriers. Between them one can iterate the positive resolvent of $-\Delta+L$ with $L$ bounding the derivative of the right side. Elliptic regularity gives a smooth solution. Positivity of the linearized $-\Delta+2ae^{2v}+2be^{-2v}$ in the energy sense gives uniqueness and smooth dependence. This uses only nonzero integrals of the two coefficients. Their zero sets may intersect. Put
$$
 (\widehat x,\widehat y,\widehat Z)=(e^v x_c,e^{-v}y_c,Z_c+dv).
$$
These data are unchanged by any smooth change of the starting boost.

When either trace vanishes identically use $(0,0,Z_c)$. This is approached by constant boosts after the co-closed reduction. If exactly one trace vanishes identically, integration of the equation excludes a finite minimizer. To check continuity let a sequence of smooth data tend smoothly to such a stratum or to a double zero. For each $k$ on the compact surface,
$$
 \|x_c\|_{C^k}\le C_k \|y_0\|_2^{1/2}
 \|x_0\|_2^{1/2-(k+2)/m}\|x_0\|_{H^m}^{(k+2)/m},
 \quad m>2(k+2),
$$
by Sobolev interpolation, with the symmetric bound for $y_c$. Thus both fields tend smoothly to zero. The barriers send $v$ to zero uniformly and the equation gives smooth convergence by elliptic bootstrapping. The reduced data extend continuously. This also handles sign-changing traces.

In the physical surface metric use $(2\widehat x/R,2\widehat y/R,\widehat Z)$ in (1), with the component area radius in this substitution. Use the total area radius in (3)–(4) and in the matrix. For components of the momentum retain the polar frame or explicit axes of §5, including the choice of basis at a tie. Only the scalar readings are claimed to be independent of that basis.

The signed operator $F$ uses these reduced data and the intrinsic spin metric. In (1) set $A=2\widehat x/R$ and $B=2\widehat y/R$ only after making the above componentwise reduction. The limit at a one-sided degeneracy concerns the operator, even when the auxiliary observer has no finite limit. Its indexed levels pass to the limit by the gap transport in §3 of the main text. Therefore the dominant-energy sign and vanishing on achronal Minkowski fillings pass from the actual frames. At both ends $x=1+O(1/r),y=1+O(1/r),Z=O(1/r)$ in the scaled metric. The [O6 argument](observers.md) applies with $a,b$ depending on the traces alone. The boost is $O(1/r)$ in $W^{1,q}$ for fixed $q>2$. Equivalently the bounded-boost calibration gives $D_f=I+O(1/r)$. The aligned ADM and Bondi–Sachs limits are unchanged. On the earlier one-sided sphere $x=1,y=t>0,Z=0$ the balanced traces are $\sqrt t$ and the unit-radius mass is $1-\sqrt t$. The extension is continuous but loses differentiability at zero.

## 3. A boundary of this remedy

One cannot insert the reduced traces alone into the residual estimate (5). That estimate uses the full second forms. For instance fix $x=1$, $y\downarrow0$ with a fixed nonzero $Y_0$ and constant data on a flat torus. Then $e^{-C_0}Y_0=y^{-1/2}Y_0$ diverges. This is an algebraic obstruction to transferring the old convergence proof.

If zero for arbitrary Minkowski fillings is essential, a separate trace-only **weaker rigidity** variant uses the two least singular values of $F$:
$$
 \tilde e_j=\min(\alpha_j,\sigma_j^{\uparrow}(F)),\qquad j=1,2.
$$
Here $\alpha_j$ are the indexed signed levels. The singular values in increasing order are continuous by the min–max principle for $\|F\psi\|/\|\psi\|$ or finite-window gap transport. In any genuine Minkowski frame two parallel traces give two independent kernel elements. The signed levels are nonnegative there by the index sign theorem. Both capped levels therefore vanish, also in limits of genuine frames. Under the energy hypothesis the new levels remain nonnegative. They agree with the signed readings on the cylinders and at both large-sphere ends because the two indexed levels there are nearest zero in absolute value. For this option use the same cap at every surface, without a test on the ambient geometry. As in (5), the ordered readings can be assigned to the indexed frame and the previous rule used at ties.

The tradeoff is real. On the reversed round collar of the [§5 counterexample](proof.md), $x=y=-1$, $F=D_S+1/R$, signed levels $2/R$ and two zero modes from a different shell. The capped prescription gives zero despite curvature in the filling. The singular cap only tests a contracted equation. The singular cap is an auxiliary option with this limitation. For the achronal flat test the uncapped signed version has the stronger motivation.

## 4. Remaining ambiguity

No uniqueness conclusion for smooth nonanalytic extrapolations on $xy<0$ follows from the two physical tests. For example add a smooth nonnegative weight supported strictly inside $xy<0$. It leaves every positive-trace test unchanged. The relative coefficient of the connection penalty is also unconstrained by homogeneous cylinders. The next useful discriminator would be a nonsymmetric surface with a prescribed independent measurement, capable of distinguishing those coefficients. Tests of exact symmetry cannot do this.
