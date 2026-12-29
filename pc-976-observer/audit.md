# Tests, counterexamples and scope

## A. Can the theorem include negative spherical mass?

A compact regular example rules out such an extension retaining the dominant-energy positivity test. Use a static spacetime with spatial ball
$$
 -dt^2+du^2+r(u)^2 d\omega^2,\qquad
 r(u)=u-u^3/3,\qquad 0\le u\le 3/2 .
$$
The centre is smooth by oddness and unit initial derivative. The metric extends beyond the outer end. Set $v=u^2$, $w=1-v/3$. The radial and angular sectional curvatures are $a=-r''/r=2/w$ and $c=(1-r'^2)/r^2=(2-v)/w^2$ by the warped metric curvature formula. Thus in units of $8\pi$ the density and principal pressures are $\rho=2a+c$, $P_r=-c$, $P_\theta=P_\phi=-a$ from the product Einstein tensor. The combinations $(\rho+P_r)w^2=4w$, $(\rho+P_\theta)w^2=4-5v/3$ are positive, as are $(\rho-P_r)w^2=8-10v/3$ and $(\rho-P_\theta)w^2=8-3v$ throughout. This is strict spacetime dominance.

At $u=\sqrt2$ one has $b=0$, $k=r'=-1$, $8\pi$ times physical density equal to $12$ and $m_{\rm MS}=0$. The new measurement vanishes by the round calculation, even though the filling has strict dominance everywhere. This is a counterexample to any unconditional rigidity claim for this rule. Indeed every exact spherical mass prescription on this domain faces that test. At $u=3/2$ the areal radius is $3/8$, $k=-5/4$, and $m_{\rm MS}=-27/256$. A separate check is differentiation, giving $m_{\rm MS}'=\rho r^2r'/2$ in our rescaled convention. The areal radius already had its maximum at $u=1$, where both expansions vanish. The example does not concern outward increasing spheres all the way from a regular centre. The calibrated result claims exact agreement only for $p\le1$.

## B. How special is the zero of both expansions?

At the double marginal round cut of [Geometry, §3](spherical-geometry.md), both second forms vanish and $Z=0$ in the input gauge. If just one null form vanishes, even a round metric may exhibit a linear change. At fixed areal radius take $k=1/2$ and $b=1/2-t$. The difference of the new mass divided by $R$ from $1/2$ is $(-t+t^2)/2$. Such a smooth family is realized at latitude $\cos\chi=1/2$ on time-zero slices of the closed models of [§4](round.md), keeping $a(0)=R/\sin\chi$ fixed and setting $\dot a=(1/2-t)/\sin\chi$ with $a$ linear in spacetime time. The change in the original data is of order $|t|$. These spacetimes obey strict dominance. Thus no universal quadratic bound in the original data at all single marginal round cuts is compatible with spherical agreement.

In the balanced convention there is a matching upper bound for small $C^6$ perturbations of this type of base cut. In a symmetric gauge one tensor, say $X$, has a smooth nonzero limit, the other $Y=O(\delta)$, the metric error and $Z$ are $O(\delta)$. After the co-closed step the same estimates hold in $H^4$. The interpolation estimate in [Geometry, §2](spherical-geometry.md) gives both reduced tensors $O(\sqrt\delta)$ in sup norm. Applying the cluster argument of §3 with perturbation size $\sqrt\delta$ gives $M/R=I/2+O(\delta)$ in any spatial axes. The example just computed proves sharpness. One must distinguish the perturbation in the initial smooth data from the perturbation after balancing.

## C. Does this select a unique observable?

No. For example replace $w$ in (1) by $\beta w$, $0<\beta\le1$ constant. The same spherical argument, sign tests, bounded-set estimate, switch removals and quadratic bound hold. The interpolation changes at $u>v>0$ with $u+v\ne2s$. This also happens on actual data immediately after the second crossing in [Switches, §3](switches.md). There $u>v$ and $u+v>2s$ by continuity. This continuous freedom shows how little physical uniqueness follows from the tests. We chose $\beta=1$ for concreteness. The old extremum under the operator bound of [U, selection] cannot be imported. At $k=0$, $b=\sqrt8$ the old dimensionless readings are 3 and the new ones $9/2$, above that bound.

For a separate limit check, on the small geodesic spheres in [P, §6] with $K$ zero at the centre in the prescribed slice frame, the same comparison as at infinity has errors $O(r^2)$ in dimensionless operator norm from $H^1$ to $L^2$. Thus $s=1+O(r^2)$ and the hard cap is inactive. Since $M_0=O(r^3)$, the identity in [Geometry, §4](spherical-geometry.md) gives $M-M_0=O(r^5)$. This retains the leading matter term in that setting. It gives no general vacuum coefficient or monotonicity law.

## D. Reproducibility

Run these commands in this directory with Python 3 and assertions active.

~~~text
python3 -IB controls.py
python3 -IB stress.py
~~~

* [Controls](controls.py) and [output](controls.txt) use exact fractions. The round test checks both diagonal minors and the determinant of each residual block after subtracting the proposed ground level. The finite frequencies supplement the all-frequency argument in the paper. The sample frequency $101/100$ checks slopes algebraically. It is not a fitted eigenvalue.
* [Stress checks](stress.py) and [output](stress.txt) compare a fraction-free rearrangement of the interpolation before the final division against the first implementation, check the two marginal orders and test a four-dimensional model with split eigenvalues. In that model the two traces cancel to first order. Rescaling with unequal trace derivatives is a negative control. These matrices are illustrative and do not model a verified embedding.
* The scripts are internal numerical or algebraic checks. The geometric variations, infinite-dimensional index argument, uniform estimates and end comparisons require mathematical review. No independent implementation or expert verification is claimed.
