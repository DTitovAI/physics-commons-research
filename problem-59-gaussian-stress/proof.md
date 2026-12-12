# Sharp Gaussian stress bounds and two conservation tests at the Onsager exponent

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Partial mathematical result for [OpenPhysics Problem 59](https://openrsi.foundation/openrsi-physics/#task-frontier-onsager-endpoint). AI-assisted work.

## 1. Statement

Let $u$ be a distributional incompressible Euler solution on a time interval times $\mathbb T^3=(\mathbb R/2\pi\mathbb Z)^3$ with $u\in L^\infty_t C^{1/3}_x$. Write $G_\ell$ for Gaussian convolution of **standard deviation** $\ell$, applied to the periodic extension, and set
$$
 m=G_\ell u,\quad C=G_\ell(u\otimes u)-m\otimes m,\quad
 B=\ell\nabla m,\quad \Pi_\ell=-C:\nabla m.
$$
The gradient has entries $\partial_j m_i$. The colon denotes Frobenius contraction. Define $x\ge y\ge z\ge0$ as the square roots of the three eigenvalues of $C$, $t_*=(\operatorname{tr}C)^{1/2}$ and
$$
 \Psi(C)=(x^2-y^2)\min(x,y+z)+(y^2-z^2)z .
$$

1. At every filter point,
$$
 |\ell\Pi_\ell|\le\Psi(C)\le\tfrac49 t_*^3. \tag{1}
$$
The first bound is the exact maximum given the covariance and the Gaussian regression and incompressibility constraints. Both bounds are sharp for local Gaussian samples of smooth divergence-free fields on Euclidean space. Periodic fields approach them at small scales. Nonzero equality in the second bound requires eigenvalue ratio $7:1:1$.
2. Put $\gamma=\sqrt[3]{16}$ and $\alpha=\gamma-1$. The corrected contraction obeys
$$
 |C:B-\alpha\det B|\le K t_*^3,\qquad
 K=\frac{4}{3\sqrt{3(2+\gamma)}}=0.3620899556\ldots. \tag{2}
$$
This is the smallest uniform constant obtained by subtracting any fixed scalar multiple of $\det B$ under those same pointwise constraints. At the critical regularity $\det B/\ell$ tends to zero in distributions.
3. Define the local energy defect $D$ by
$$
 \partial_t(|u|^2/2)+\nabla\cdot[(|u|^2/2+p)u]=-D.
$$
It has a bounded density. For every nonnegative smooth compactly supported test function $\varphi$ and $H_\ell=C/\ell^{2/3}$,
$$
 \int\varphi |D|\le \liminf_{\ell\downarrow0}\int\varphi\Psi(H_\ell),
 \qquad
 \int\varphi |D|\le K\liminf_{\ell\downarrow0}\int\varphi(\operatorname{tr}H_\ell)^{3/2}. \tag{3}
$$
The second estimate improves the coefficient obtained by applying the second part of (1) directly, by about 18.53%. It controls the limiting defect. It does not replace the pointwise bound on the uncorrected flux.
4. Either of the following scale tests, along a sequence tending to zero in local spacetime measure, implies local energy conservation:
$$
 (\operatorname{tr}H_\ell)\operatorname{tr}(H_\ell^3)
 -(\operatorname{tr}H_\ell^2)^2\ \longrightarrow\ 0; \tag{4}
$$
$$
 \tfrac49(\operatorname{tr}H_\ell)^{3/2}-|\Pi_\ell|\ \longrightarrow\ 0. \tag{5}
$$
In (4), a scalar multiple of an orthogonal projection of **any** rank is allowed, with freely changing orientation. Test (5) treats near saturation of the uncorrected pointwise bound, including sign changes. Neither hypothesis is shown to follow from the endpoint assumption alone.

## 2. Gaussian regression and exact optimization

Take $X$ standard normal in $\mathbb R^3$, $V=u(\cdot,r+\ell X)$ at the time and position considered. Differentiating the Gaussian kernel gives $B=\mathbb E[(V-m)X^\top]$. Expanding the covariance of $V-m-BX$ and using $\mathbb E[XX^\top]=I$ gives
$$
 C-BB^\top\succeq0,\qquad \operatorname{tr}B=0. \tag{6}
$$
The trace condition is incompressibility. Work in an orthonormal eigenframe of $C$, transforming both vector and coordinate indices. The diagonal entries $d,e,f$ of $B$ sum to zero and have absolute values at most $x,y,z$. Thus $|d|\le M=\min(x,y+z)$ and
$$
 C:B=(x^2-y^2)d-(y^2-z^2)f .
$$
Take $(d,e,f)=(M,z-M,-z)$ with zero off-diagonal entries. This is feasible since $z\le M\le y+z$, and yields $\Psi$. It also proves the weighted median representation $\Psi=\min_c[x|x^2-c|+y|y^2-c|+z|z^2-c|]$: tracelessness gives the upper bound for every $c$, and $c=x^2$ for $x\ge y+z$ or $c=y^2$ otherwise gives equality.

For $a=y+z$, direct expansion using $t_*^2=x^2+y^2+z^2$ gives
$$
 \tfrac49 t_*^3-\Psi =
 \tfrac34(a-2t_*/3)^2(a+4t_*/3)
 +\tfrac54 a(y-z)^2+(x^2-y^2)(a-M). \tag{7}
$$
All three terms are nonnegative. At nonzero equality $y=z=t_*/3$ and $x=\sqrt7\,t_*/3$. Conversely this ratio attains equality. The normalized gap (7) quantifies departures from the ratio.

For these maxima the algebraic constraints are realizable. More generally if $R=C-BB^\top$ is diagonal and nonnegative in some common coordinate system, put, with cyclic indices,
$$
 V_i(X)=(BX)_i+\sqrt{R_{ii}}\,(X_{i+1}^2-1)/\sqrt2 .
$$
The centered quadratics are orthonormal and orthogonal to the linear functions under the standard normal law. Their derivatives in their own output directions vanish, so the field is divergence free. This construction works for arbitrary $B$ satisfying (6) after an orthogonal change diagonalizing $R$.

For the periodic approximation decompose this field into homogeneous components $V_j$ of degrees $j=0,1,2$, each divergence free. Then $\operatorname{curl}(V_j(X)\times X/(j+2))=V_j(X)$. Multiply the summed potential by a smooth cutoff equal to one on the ball of radius $L$, zero outside radius $2L$, with gradient $O(1/L)$, and take its curl $W_L$. Use $\ell=1/L$ and periodically extend $\ell^{1/3}W_L(r/\ell)$ from the fundamental cube. The support stays inside its boundary. At the origin, after dividing the sampled velocity by $\ell^{1/3}$, it agrees with $V$ on $|X|\le L$. On the complement the rescaled periodic sample is uniformly bounded by a constant times $1+L^2$. Gaussian tails give convergence in $L^2$ and hence of normalized $C,B$ and the contractions. This tests universal pointwise constants across smooth fields. It does not give a single anomalously dissipative solution or a uniform bound on the norms of this family.

## 3. The determinant correction

By homogeneity take $\operatorname{tr}C=1$ (the zero case is immediate). Decompose $B=S+W$ with $S$ symmetric traceless and $Wv=w\times v$. In a positively oriented eigenbasis let $a\ge b\ge c$ be the eigenvalues of $S$, $s=-c$, $q=a^2+b^2+c^2$ and $r=|w|^2$. Both $a,s$ are nonnegative. Since $\operatorname{tr}R=1-q-2r\ge0$, we have $0\le r\le(1-q)/2$. Using $W^2=ww^\top-rI$,
$$
 (BB^\top):S=3abc-w^\top S w,\qquad
 \det B=abc+w^\top S w .
$$
The first follows by tracing against $S$ and the second by expanding the determinant in this basis. Also $R:S\le a\operatorname{tr}R$. For $2\le g\le4$,
$$
 C:B-(g-1)\det B
 \le (4-g)abc+a(1-q-2r)+g s r. \tag{8}
$$
This is affine in $r$. Bound its two endpoint values separately.

* At $r=0$ the expression is $a-(g+2)a^3/4-(6-g)a(b-c)^2/4$. It is at most $4/(3\sqrt{3(g+2)})$, reached with $b=c=-a/2$ and $a=2/\sqrt{3(g+2)}$.
* At $r=(1-q)/2$ it is $gs/2-(g+2)s^3/2-(g-2)s(a-b)^2/2$. It is at most $g^{3/2}/(3\sqrt{3(g+2)})$, reached with $a=b=s/2$ and $s=\sqrt{g/(3(g+2))}$.

The cubic maxima follow from $2p v_*/3-(p v-q'v^3)=q'(v-v_*)^2(v+2v_*)$ when $p=3q'v_*^2$ and $v,v_*\ge0$. Choose $g=\gamma$ to equalize the two values. Changing $B$ to $-B$ proves (2).

To verify optimality over **all** constant determinant multipliers, use the two maximizers at $g=\gamma$. In the first, take $W=0$, $R=(1-q)e_1e_1^\top$. In the second, use $w=\sqrt{(1-q)/2}\,e_3$ and $R=0$. In each, $q<1$, $C=BB^\top+R$ is admissible and (8) is tight. The determinants are respectively $a^3/4>0$ and $-s(1-s^2)/2<0$. Decreasing the multiplier raises the first example's value, and increasing it raises the second. The argument is an optimization over local information. No optimality of $K$ among estimates using the full Euler dynamics is asserted.

## 4. Passing to the defect

The bounded critical seminorm $L$ gives
$$
 \operatorname{tr}C \le \mathbb E|V-u(\cdot,r)|^2
 \le L^2\ell^{2/3}\mathbb E|X|^{2/3}.
$$
Hence $H_\ell$ and $F_\ell=B/\ell^{1/3}$ are bounded uniformly by (6), and so is $\Pi_\ell$. Choose the zero-mean pressure from the periodic double Riesz transform of $u\otimes u$, in particular locally $L^{3/2}$. The filtered equation gives
$$
 \partial_t(|m|^2/2)+\nabla\cdot[(|m|^2/2+G_\ell p)m+C m]=-\Pi_\ell .
$$
For fixed $\ell$ the time derivative of $m$ is given by the spatially filtered equation and is locally integrable in time with smooth spatial values, justifying the product rule. The terms on the left converge distributionally by strong local $L^3$ convergence of $m$, strong $L^{3/2}$ convergence of the filtered pressure and $C\to0$. Thus the flux has the unique distributional limit $D$, with weak-star convergence on compact subintervals in $L^\infty$.

For any smooth vector field $m$, each row of $\operatorname{cof}\nabla m$ has zero divergence by equality of mixed derivatives. Thus
$$
 \frac{\det B}{\ell}=\ell^2\det\nabla m
 =\frac{\ell^2}{3}\nabla\cdot[(\operatorname{cof}\nabla m)^\top m].
$$
Its pairing with a fixed test is $O(\ell^{2-4/3})$ because $m$ is bounded and $\nabla m=O(\ell^{-2/3})$. Therefore $-H_\ell:F_\ell+\alpha\det F_\ell$ has the same weak-star limit as $\Pi_\ell$ for each fixed $\alpha$. Test (1) and (2) against functions dominated by $\varphi$ and take the supremum after passing to the limit, or use lower semicontinuity of weighted $L^1$ norms. This proves (3).

## 5. Two different ways to force conservation

For nonnegative eigenvalues $\lambda_i$ of $H$, the expression in (4) equals
$$
 \sum_{i<j}\lambda_i\lambda_j(\lambda_i-\lambda_j)^2.
$$
It vanishes exactly when all nonzero eigenvalues agree, including rank zero. That is precisely the zero set of $\Psi$, as is seen directly from its two nonnegative summands. Boundedness, compactness and continuity imply that (4) forces $\Psi(H_\ell)\to0$ in measure and hence in local $L^1$. This gives the first criterion.

For the second one consider the compact set of normalized pairs $(H,F)$ with $0\preceq FF^\top\preceq H$, bounded trace and $\operatorname{tr}F=0$. If $\tfrac49(\operatorname{tr}H)^{3/2}=|H:F|$ and $H\ne0$, reverse the sign of $F$ if necessary. In the eigenframe of $H$, (7) and $H:F=\Psi(H)$ force
$$
 F_{11}=2t_*/3,\qquad F_{22}=F_{33}=-t_*/3,
 \qquad t_*=\sqrt{\operatorname{tr}H}.
$$
Indeed the first diagonal is maximal, forcing both others to their individual lower bounds. The last two rows have no remaining norm for any other entries. The first row may have off-diagonal entries, but $\det F=2t_*^3/27$ regardless. Hence $H:F=6\det F$ for either sign and also at $H=0$. By compactness, (5) implies $H_\ell:F_\ell-6\det F_\ell\to0$ in local $L^1$. The determinant has zero distributional limit, so $D=0$.

For either test, spatial integration gives constant total energy in distributions. For pointwise times take the usual weakly continuous representative. Pairings with smooth divergence-free tests are continuous by the equation. The uniform spatial Hölder bound makes the range precompact in $L^2$ by Arzelà–Ascoli, so this representative is strongly continuous there.

Equivalently, if $D$ is nonzero in a compact spacetime region, it costs a positive spacetime fraction away from the zero set in (4) at **every** sufficiently small scale on a neighborhood of that region. The analogous statement holds separately for the gap in (5). Otherwise a sequence of thresholds and exceptional fractions tending to zero would contradict the corresponding test. These two fractions need not occupy the same points.

## 6. A critical example whose rough direction rotates with scale

Set $u=(\operatorname{Re}f(z),\operatorname{Im}f(z),0)$, constant in time, with
$$
 f(z)=\sum_{n\ge1}2^{-n/3}e^{i\log n}\sin(2^n z).
$$
This is a stationary Euler shear with zero pressure. Splitting the series at the inverse displacement and using $|\sin(a+h)-\sin a|\le\min(2,|h|)$ proves $C^{1/3}$. For $2^{-m-1}<\ell\le2^{-m}$, the $L^2_X$ norm of each term in the increment divided by $\ell^{1/3}$ is bounded by a constant times $2^{2(n-m)/3}$ for $n\le m$ and $2^{-(n-m)/3}$ for $n>m$. These bounds are summable in $n-m$. At fixed $n-m$ the component orthogonal to the horizontal angle $\log m$ tends to zero uniformly in $z$, since $\log n-\log m\to0$. Taking a finite window and then its tails shows that the normalized covariance approaches the rank-at-most-one cone uniformly. Test (4) applies.

In contrast the normalized trace has spatial average
$$
 \frac1{2\ell^{2/3}}\sum_{n\ge1}2^{-2n/3}(1-e^{-\ell^2 2^{2n}}),
$$
bounded below at every small scale by its $n=m$ term. For any fixed nonzero horizontal projection, along a subsequence the angular projection is bounded away from zero since $\log n$ is unbounded with step tending to zero. Its Fourier coefficient at $2^n$ then has size comparable to $2^{-n/3}$. Taking a shift $\pi/2^n$ shows that the critical $L^3$ increment quotient fails to tend to zero in that projection. This checks that (4) permits genuine critical roughness and has no fixed preferred horizontal direction. Energy conservation for this particular shear is immediate from stationarity.

## 7. Relation to prior results and scope

The filtered balance follows the commutator approach of [Constantin, E and Titi](https://web.math.princeton.edu/~weinan/pdf%20files/onsager.pdf). For rougher solutions see [Isett](https://arxiv.org/abs/1706.01549). For critical spaces see [De Rosa and Inversi](https://arxiv.org/abs/2307.09189) and [Drivas](https://arxiv.org/abs/2601.09619). Gaussian stresses and gradient expansions are established tools, see [Eyink](https://arxiv.org/abs/nlin/0512022) and [Alexakis and Chibbaro](https://arxiv.org/abs/2004.14453). The determinant cancellation is related to the Betchov identities, see [Carbone and Wilczek](https://arxiv.org/abs/2112.12820). We use the local cofactor identity directly.

The claims offered for review are the explicit spectral optimum, the optimum within the determinant-corrected algebraic family and the two resulting scale tests. No priority claim is made for the basic filtering, regression, null Lagrangian or compactness arguments. The [registered problem](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-onsager-endpoint) requires a full Lean resolution. The accompanying Lean file only verifies selected finite-dimensional calculations. We have neither a proof of unconditional conservation at the endpoint nor a dissipative example.
