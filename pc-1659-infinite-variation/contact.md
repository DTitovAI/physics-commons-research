# A continuous family on a contact curve

Here a single field is linearly degenerate in a neighborhood of $u_*$. This suffices in particular in the remaining case of [the theorem](proof.md). Let $R$ be a smooth integral curve of its right eigenvector, with $R(0)=u_*$. On a small fixed parameter interval it is bi-Lipschitz, $\lambda_i(R(h))=c$, and $f(R(h))=cR(h)+\text{constant}$.

Use all scalar profiles supported on $[0,1]$ of small amplitude with common modulus

$$
 |h(x)-h(y)|\le B r\sqrt{\log(e/r)},\quad 0<r=|x-y|\le1.
$$

Include all translations of $R(h)$. This family contains profiles of infinite total variation. For example, for each integer $j\ge2$ put $\lfloor e^{j^2}/(10j^2)\rfloor$ consecutive disjoint triangular teeth of base $e^{-j^2}$ and slopes $\pm j$ in the interval. Concatenate these blocks from left to right. The total length is below one and the total variation diverges like the harmonic series. For two points on one tooth use the slope for separations up to the base. For points on different teeth bound each height by its distance to the intervening endpoint times the slope, using monotonicity of the modulus. Extend by zero and scale down. One can independently reduce each tooth height. Compactness for the unshifted class follows from equicontinuity. The union over translations is compact locally in $L^1$ since unbounded shifts locally tend to $u_*$. Translation by $ct$ is a jointly continuous weak evolution.

## Why identity diffusion selects translation even for a curved contact

Fix any $T<\infty$. Mollify $h$ at length $\epsilon$ with a smooth compactly supported kernel, writing $h_\epsilon$ for the result. For $K=1+\sqrt{\log(e/\epsilon)}$ and $0<\epsilon<1$,

$$
 \|h_\epsilon-h\|_\infty\le C\epsilon K,\qquad
 \|h_\epsilon'\|_\infty\le CK .
$$

These follow by subtraction of the central value in the convolution. Let $q(t,x)$ be the heat evolution with diffusivity $\epsilon$ of $h_\epsilon$ evaluated at $x-ct$. Then $q_t+cq_x=\epsilon q_{xx}$, $|q_x|\le CK$, and $q-h(x-ct)$ tends to zero uniformly up to $T$ by the common modulus (or the bound $C K\sqrt{\epsilon T}$ for the smoothed profile). The approximate solution $v=R(q)$ has defect $-\epsilon R''(q)q_x^2$.

Write the **actual** solution from $R(h)$ as $u=v+P(q)z$, where the columns of $P$ form a smooth eigenbasis at $R(q)$. Use a smooth flux continuation and restrict provisionally to $\|z\|_\infty\le\epsilon^{3/4}$. Direct subtraction and multiplication by $P^{-1}$ give

$$
 z_t+\Lambda(q)z_x-\epsilon z_{xx}=F,\qquad
 |F|\le C\big[(K+\epsilon K^2)|z|+(|z|+\epsilon K)|z_x|+\epsilon K^2\big].
$$

Indeed $P_t-\epsilon P_{xx}=-cP' q_x-\epsilon P''q_x^2$. The other matrix terms are $A(u)P_x z$, $-2\epsilon P_xz_x$, and $(A(u)-A(v))(v_x+Pz_x)$ up to sign and the bounded inverse. In particular the estimate requires no a priori second derivative of $h$. The diagonal drifts have derivative bounded by $C K$.

For a scalar homogeneous diagonal evolution over length $\sigma\le c_0/K$ the sup norm does not increase and the derivative norm is bounded by $C(\epsilon\sigma)^{-1/2}$ times the initial sup norm. Indeed apply $\partial_t+\lambda\partial_x-\epsilon\partial_{xx}$ to $y^2+\epsilon\sigma y_x^2$ for the homogeneous solution $y$, with $\sigma$ elapsed time. The coefficient of $\epsilon y_x^2$ is at most $-1+2CK\sigma$ and the remaining term is nonpositive. This proves the bound by the maximum principle for small $c_0$.

On a slab of length $\ell\le c_0/K$ set $Z=\sup\|z\|_\infty+\sup_{\sigma>0}\sqrt{\epsilon\sigma}\|z_x\|_\infty$ with elapsed time $\sigma$. Duhamel for the diagonal homogeneous flows gives

$$
 Z\le C\|z_{\rm start}\|_\infty+C\epsilon K^2\ell+
 C\left[(K+\epsilon K^2)\ell+
 (\epsilon^{3/4}+\epsilon K)\sqrt{\ell/\epsilon}\right]Z.
$$

This uses $\int_0^\sigma((\sigma-r)r)^{-1/2}\,dr=\pi$. The norm is finite at an initially rough profile by the short heat estimate in [Localization](locality.md) for fixed viscosity. Choose $c_0$ small and then $\epsilon$ small to absorb the last term. Iterate on $O(1+TK)$ slabs starting at $\|z(0)\|_\infty\le C\epsilon K$. The resulting bound $C_T e^{C_T K}\epsilon K=o(\epsilon^{3/4})$ closes the bootstrap by continuity. Therefore the solution stays in the chosen neighborhood and converges to the translation, uniformly on $[0,T]$.

This works from every translated profile itself. On overlap with the small-variation domain the selections must coincide. Gluing the two closed sets as in the main proof finishes the theorem.
