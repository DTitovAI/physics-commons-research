# A spherical calibration for spinor four-momentum with quadratic stability at a double marginal sphere

## 1. Question and answer

Take the index-labelled boundary measurement of [P, §5] or its version without a specified lift [U, §3]. On a round cut with time-symmetric outward expansion parameter $k=1/2$ it gives $m/R=1/2$, while the spherical mass gives $3/8$. On a time-symmetric equator the two numbers are $1$ and $1/2$. Can one change the readings, keep their signs and zeros and both four-vector limits, recover the nonnegative Misner–Sharp value, and control the response to a small nonsymmetric perturbation at the equator?

**Theorem.** Yes, with the following rule. On symmetric round data it gives zero spatial momentum and exactly $m_{\rm MS}$ whenever $m_{\rm MS}\ge0$, including trapped spheres and both orientations of the areal slope. Near a round sphere with vanishing second forms and zero normal connection in a common gauge, the entire dimensionless matrix changes from $I/2$ by at most second order. This order is sharp. There is a Lipschitz estimate for the two readings on bounded sets of reduced data. Its linear growth in the size of the data cannot be removed. Two actual failures of simpler calibrations and a tradeoff for the new one are proved in [Switches](switches.md). See [Geometry](spherical-geometry.md) for the operator conventions, the observer, the inherited hypotheses on the sign and limits, and the second-order proof. References are in [the guide](README.md).

This is a separate measurement. It changes the numerical values in the earlier proposals. No change to their definitions is needed.

## 2. The four levels and the two residuals

Take a connected smooth closed surface of area $4\pi R^2$. Use the normal data in the [specified frame or the balanced frame](spherical-geometry.md). For each boundary spin structure $\sigma$ used, let $\alpha_j^\sigma$ be the signed levels of $F$ with the reference count of [P]. Include the two immediately preceding labels $-1,0$ in addition to $1,2$. Let $d_j^\sigma$ be the two smallest singular values of the tangential spacetime derivative. Use a single induced lift or the finite set $\mathcal B$ of all bounding lifts as in [U]. With $N$ the number used, put
$$
 s=\frac{R}{4N}\sum_\sigma(\alpha_1^\sigma+\alpha_2^\sigma-
                        \alpha_0^\sigma-\alpha_{-1}^\sigma),\qquad
 u_j=R\max_\sigma\alpha_j^\sigma,\qquad
 v_j=\sqrt2 R\min_\sigma d_j^\sigma,\quad j=1,2 .
$$
Thus $s\ge0$ is half the separation of the two pair means, averaged over lifts. It is insensitive to adding a scalar constant to $F$ with labels continued. The old readings in dimensionless units were $\min(u_j,v_j)$. Our reason for the two extra levels is that a scalar shift and a spectral scale must be distinguished.

For each pair of numbers $u,v$ set
$$
 X_s(u,v)=
 \begin{cases}
 u,&u\le v,\\
 u-\dfrac{d^2}{d+w},\quad d=u-v,\quad
 w=v\left(\dfrac{u+v-2s}{u+v+2s}\right)^2,&u>v .
 \end{cases}                                                   \tag{1}
$$
The denominator in the ratio is positive on its branch. The square makes $w$ vanish on the reflected spherical relation $u+v=2s$. For fixed $w>0$ the subtraction starts at second order when $u$ crosses $v$. Now use
$$
 H_s(x)=\tfrac12\big(s^2+(x-s)|x-s|\big),\qquad
 q_j=H_s(X_s(u_j,v_j)).                                         \tag{2}
$$
Sort the two outputs $q_{(1)}\le q_{(2)}$ before assigning them to the ordered axes, with the same axis convention as [P, U]. In the chosen reference space the answer is
$$
 M=R V^\dagger\operatorname{diag}(q_{(1)},q_{(2)})V
   =E I-\mathbf P\cdot\boldsymbol\sigma,\qquad
 E=\tfrac R2(q_1+q_2),\qquad m=R\sqrt{q_1q_2}                    \tag{3}
$$
where the scalar mass formula is used for nonnegative readings. $V$ is unitary. Coincident outputs require no axis choice. We make no canonical direction claim on general surfaces.

On the active branch $X_s=v+dw/(d+w)$ and $0\le w\le v$. Therefore
$$
 \min(u,v)\le X_s\le u,\qquad v\le X_s\le 2v\quad(u>v).
$$
$H_s$ is strictly increasing and vanishes at zero. The sign and the vanishing of each unsorted reading agree exactly with those of its predecessor. Thus the future-cone test, flat cancellation, and also any old zero on curved data pass through. The old upper bound by the residual need not pass through.

There is a limited extremal reason for (2). The lower branch $sx-x^2/2$ ends at $x=s$ with derivative zero. Among $C^1$ continuations with derivative of Lipschitz constant at most one, the largest values for $x>s$ come from derivative $x-s$, by integration. This gives (2). A nondecreasing $C^2$ continuation of that lower branch is impossible since its second derivative there from the left is $-1$. These design constraints do not determine a uniquely physical prescription.

## 3. All symmetric round cuts

In a symmetry-adapted normal frame write $h=k g/R$, $K_T=b g/R$, $Z=0$ on the round metric $g=R^2\omega$. Here $k=\nu(R)$ and $b=n(R)$ in spherical symmetry. In the convention of [Hayward, (4)](https://arxiv.org/pdf/gr-qc/9408002#page=4),
$$
 p=k^2-b^2,\qquad m_{\rm MS}=\tfrac R2(1-p).
$$
The spin structure is unique. In the notation of [Geometry](spherical-geometry.md), $RF=RD-kI-b\Gamma$. The unit sphere Dirac operator has levels $\pm n$ of complex multiplicity $2n$ for positive integers $n$ and anticommutes with $\Gamma$. Turning off the reference chirality term, turning on $-b\Gamma$ and finally translating by $-k$ keeps the labelled pairs at $-k\pm\sqrt{1+b^2}$, each twice. Hence $s=\sqrt{1+b^2}$ and $u_1=u_2=s-k$.

To compute the residual, expand the derivative square. The two parallel matrix coefficients in $R\mathcal A$ are $k c_a/2$ and $b\sigma_a/2$. The first is skew, the second Hermitian, and their mixed product gives $2kb\Gamma$ in the doubled square. Lichnerowicz gives $R^2\nabla^*\nabla=(RD)^2-1/2$. On the $n^2$ block of $(RD)^2$ this yields
$$
 2R^2\mathcal A^*\mathcal A
 =(2n^2-1+k^2+b^2)I-2kRD+2kb\Gamma .
$$
Its smaller eigenvalue is
$$
 (\sqrt{n^2+b^2}-|k|)^2+n^2-1 .
$$
For $p\le1$ we have $|k|\le s$. The minimum occurs at $n=1$ with multiplicity at least two. Thus $v_1=v_2=s-|k|$. For $k\ge0$ the input is $u=v$, and for $k<0$ it satisfies $u>v$ and $u+v=2s$. In either case $X_s=v$. Consequently
$$
 q_1=q_2=\tfrac12(s^2-k^2)=\tfrac12(1-p).
$$
This also holds at $p=0$ and $p=1$. A constant normal boost preserves $p$. In the one-sided balanced limit $p=0$ the reduced pair is zero and the formula gives $1/2$. For a nonconstant initial boost use the balanced reduction to recover the same answer. A general prescribed nonsymmetric field on a round cut is outside the round assertion.

Neither the sign hypothesis alone nor a regular centre forces $p\le1$ for an inward-decreasing radius. The [static ball](audit.md) shows why this restriction is necessary.

## 4. Regularity and the size of the price

For $s,u,v>0$ the unsorted function $(s,u,v)\mapsto H_s(X_s(u,v))$ is $C^1$. At $u=v\ne s$ the subtracted term vanishes with its first derivatives. At $u=v=s>0$, $X_s$ stays between $u$ and $v$ on the active side, and equals $u$ on the other. Thus the correction to $s^2/2$ is quadratic in the distance to that point. The derivatives of $X_s$ stay bounded on both sides as shown below, so the gradient tends to $(s,0,0)$. This assertion is about the numerical inputs. Selecting eigenvalues, taking extrema over lifts and sorting can introduce other singularities.

For $0\le s,v\le B$ and $|u|\le B$ use the sup norm on inputs. On $u>v$, writing $r=(u+v-2s)/(u+v+2s)$ gives $|r|\le1$, $v|\partial_u r|=v|\partial_v r|\le1/2$ and $v|\partial_s r|\le4$. Hence $\|\nabla w\|_1\le11$. Both partial derivatives of $d^2/(d+w)$ have modulus at most one for $d>0,w\ge0$. This gives $\|\nabla X_s\|_1\le14$. Integration on line segments extends the bound across the switch since the subtracted term lies between $0$ and $d$. For $|x|\le B$, $|\partial_x H_s|\le2B$ and $|\partial_s H_s|=|s-|x-s||\le B$. The resulting bound for either reading, also after sorting, is $29B$ times the input change.

Fix the reduced metric and Clifford action. Suppose on each lift the derivative changes by at most $\varepsilon$ as a bounded difference from $L^2$ to the one-form $L^2$ space. The residual singular values change by at most $\varepsilon$ by min-max, and the labelled eigenvalues by at most $\sqrt2\varepsilon$ by Clifford contraction and bounded perturbation. For the latter interpolate along the affine path, follow finite clusters between local cuts, and use that each eigenvalue slope is a compression of the change. At multiplicities the ordered branches keep the same bound, and the index count continues their labels. Thus the change in each $q_{(j)}/R$ is at most $29\sqrt2 B\varepsilon$. This estimate concerns reduced data and eigenvalues, with neither axis transport nor a Lipschitz claim on the unreduced observer map.

The dependence on size is necessary. At $t=0$ take the equator in
$$
 -dt^2+(R+bt)^2(d\chi^2+\sin^2\chi\,d\omega^2)
$$
where $d\omega^2$ denotes the unit two-sphere metric. The hemisphere fills it, $8\pi\rho=3(1+b^2)/(R+bt)^2$, and each pressure is $-\rho/3$. The data have $k=0$ and are already balanced. The derivative difference for $b,b'$ has norm $|b-b'|/(\sqrt2 R)$ by summing the two Pauli squares. Every exact spherical rule with vanishing spatial momentum here has both physical operator levels $q/R=(1+b^2)/(2R)$. The ratio of their change to that norm is $|b+b'|/\sqrt2$, unbounded and of order $B$ for large neighbouring $b,b'$ since $s=u=v=\sqrt{1+b^2}$. This proves the optimal growth order, with no optimality claim for the numerical constant.
