# 2. Correlations at small separation and the fusion rules

Use [the notation and estimates of Section 1](operator.md). We take a smooth compactly supported isotropic forcing covariance $\chi$, scaled so its range is order one. The stationary inertial hierarchy is
$$
 L_N F_N=\sum_{i<j}\chi(x_i-x_j) F_{N-2}(x_{\widehat {ij}}),\qquad
 F_0=1,\quad F_{\rm odd}=0 .\tag{9}
$$
Here the hats mean deletion. We take the Green-potential solution discussed in [Section 3](outer.md). The following local result only needs bounded solutions in the local form domain. It applies also to harmonic functions on a neighborhood of the fusing sets, without (9).

## 2.1. Simultaneous groups

Partition the labels into clusters and singletons. Their distinct centers stay in a compact portion of the configuration space of different centers. Write $z$ for these center variables modulo overall translation, $y$ for all internally centered coordinates, $r=|y|$ and $m=\dim y>0$. We send $r\to0$ allowing **every** internal shape in the norm, even shapes close to finer collisions. Let $L_0$ be the sum of the internal operators, and use its pencil $P$. For every finite positive target weight $M$ outside a locally finite exceptional set,
$$
 F_N(y,z)=\sum_{0\le\Re\lambda<M}\sum_{j=0}^{J_\lambda}
    r^\lambda(\log r)^j f_{\lambda j}(\theta,z)
    + U_M(y,z),\qquad U_M\in\mathcal E_M \tag{10}
$$
on the small end after a log cutoff. The coefficients are in $V$ in the angular variable, locally smooth in $z$ as $V$-valued functions. The remainder has the stated norm also after any fixed finite number of center derivatives on a smaller compact set. In particular its root mean square on dyadic annuli is $O(r^M)$, and the degree-zero term, when present, is constant in the internal angles. No claim of pointwise restriction of an arbitrary $V$ element to a diagonal is needed.

Here are the allowed degrees, described by a discrete spectral problem rather than decimal approximations to all its roots.

* The free degrees are poles of the product pencil with nonnegative real part. Only the representation spaces allowed by relabeling and simultaneous rotation of the arguments occur. Homogeneous coefficients are in the nullspace, with the polynomial rule in Section 1.3 at multiple roots.
* Forcing supplies each degree of the smaller correlation in the induced partition, plus $\gamma$ and a nonnegative integer. If no internal variable remains, start with degree zero. When deleting a label moves a center, Taylor expand the displaced center in the original internal variables.
* The intercluster terms produce shifts in $\{\gamma+j,1+j,2+j:j=0,1,\ldots\}$. Iterate the shifts and the residue prescription of Section 1.3. Exponents with zero coefficients are discarded. Repeated contributions to a given exponent are added before inversion. This is an upper list, not a claim that every channel is excited.

For one isolated cluster containing *all* points the last family of shifts is absent. For two points the degree test is explicit. On a degree $l$ spherical harmonic in the difference variable it is
$$
 (d-1)\lambda(\lambda+\beta)
       =(d-1+\xi)l(l+d-2).
$$
The regular mode uses the nonnegative root. Identical scalar insertions keep only even $l$. In the isotropic two-point sector the only regular free degree is zero. Equation (9) adds the radial powers $\gamma+2j$.

## 2.2. Control of the coefficients at a partial diagonal

On a normal annulus set $y=hY$, $1/2<|Y|<2$. Write $A_0(Y)$ for the product covariance and $W$ for the external covariance at collapsed clusters. The latter is uniformly positive on the indicated compact sets: at $h=0$ momenta on the clusters sum to the center momenta, and (2) of Section 1 applies to the different centers. Blocks in the following estimates use the original, unscaled covectors before applying the chain rule.

1. Within one internal block the normal coefficient is exactly $h^\xi A_i(Y_i)$. Between two different internal blocks it begins at $h^2$ and expands in integer powers. Each rescaled coefficient and Taylor remainder is bounded as a bilinear form by $C E_i(p)^{1/2} E_j(q)^{1/2}$, with $E_i$ at $Y_i$.
2. The internal–center block begins with a homogeneous term $h^\xi$ from the same cluster and Taylor terms of orders $h^j$, $j\ge1$, from distinct centers. Each coefficient or normalized remainder is bounded by $C E_i(p)^{1/2}|q|$.
3. The center–center block is $W$ plus powers $h^\xi$ and positive integers. It has ordinary bounded coefficient estimates. All these statements persist for derivatives in $z$.

For details, in a separated interaction $D(z_i-z_j+h(Y_a-Y_b))$ each centered sum annihilates the terms independent of its own argument. Subtract the value at $Y_a=0$ for one centered sum and take the rectangular double difference for two. The resulting smooth kernels are $O(h)$ and $O(h^2)$ respectively in any fixed finite differentiability norm in the unit variables. The kernels are solenoidal in each vector slot. To apply the sampling estimate (3) of Section 1 locally, a solenoidal field $V$ smooth on a ball admits the antisymmetric primitive
$$
 K_{ij}(x)=\int_0^1 s^{d-2}\big(x_jV_i(sx)-x_iV_j(sx)\big)\,ds,\qquad
 \sum_j\partial_j K_{ij}=V_i .
$$
Cut this primitive off beyond the evaluation ball and take its row divergence. This gives bounded norm in (3) using finitely many derivatives. For two slots apply (3) first in one slot, also to each required derivative in the other, then in the other slot. The argument applies to Taylor remainders since Taylor coefficients in $h$ preserve the solenoidal conditions.

For the same-cluster internal–center coefficient, the fields to sample are sums of columns $D(Y_a-Y_b)e$ as functions of $Y_a$ with $Y_b$ fixed. The same compact extension about $Y_b$ works at the cusp. On dyadic shells of radius $\ell$ the homogeneous field costs $O(\ell^{\xi/2})$ in $\dot H^{(d+\xi)/2}$ after smooth shell localization. The geometric sum converges, and the extension is smooth away from the cusp. Equivalently cut the primitive off inside $\ell$ as well, take row divergence, and let $\ell\to0$. Its vanishing error in that norm and uniform convergence give (3). Constants are uniform for $|Y|\le2$. This proves the claimed estimates at all finer collision scales.

In particular the physical quadratic form is comparable on a small tube to
$$
 h^\xi E_Y(p)+|q|^2 .
$$
Indeed the off-block terms have small relative norm by $2-\xi>0$ and $\min(1,\xi)-\xi/2>0$. The same relative upper bound holds for all center derivatives of the coefficients. These estimates are uniform on overlapping normal annuli and pass to the tube as forms.

## 2.3. Proof of (10)

First there is local energy regularity for arbitrarily many center derivatives. To see this work with nested tubes and difference quotients in a center variable. The local energy controls that derivative in $L^2$ by the preceding comparison. The translated weak equation for a difference quotient has the difference of the right-hand side and a divergence of a coefficient difference quotient times the translated gradient. Its pairing with a cutoff squared times the difference quotient is bounded using the relative derivative bound, the already controlled energy and Young's inequality. The cutoff terms cost at most the known $L^2$ norm of the difference quotient times fixed constants after absorption. This bounds its energy on a smaller tube. Pass to weak limits and iterate using the product rule. For (9) this works by induction on $N$: center derivatives acting on the smaller correlation are linear combinations of the smaller center derivatives. Their local $L^2$ bounds lift by integrating unused variables over a bounded set. The base case has constant right-hand factors. At configurations with no internal coordinates ordinary interior elliptic regularity applies. All these arguments also give seminorm estimates for harmonic functions in terms of the initial local $L^2$ norm, by the initial cutoff energy estimate.

On each scaled annulus $h^\gamma L_N$ has principal internal part $L_0$ in $Y$. A mixed term costs $h^{\gamma-1}$ times its coefficient, a normal cross term $h^{\gamma-2}$ times its coefficient, and a center term $h^\gamma$ times its coefficient. With the preceding estimates, the difference from $L_0$ is therefore of strictly positive order $\sigma=\min(\gamma,1)$. More precisely in cylindrical notation
$$
 r^\gamma L_N=P(\partial_t)+\sum_{\nu>0} e^{\nu t}
         B_\nu(\partial_t,\partial_z)+\mathcal R_J .
$$
The orders below any requested $J$ are from the last family in Section 2.1. Here a factor smooth on a unit annulus such as $|Y|^\gamma$ is included in the scaled operator. The coefficient estimates prove bounds from local normal energy to its dual on unit log intervals with a loss of at most two center derivatives. In the weak form integrate center derivatives onto the coefficients and solution as necessary. Each normal derivative is paired with the corresponding energy factor of the test or solution. All smooth radial multipliers on the annulus are harmless. Taylor expansion to sufficiently high order leaves a dual bound $O(h^J)$ times the local energy norms with those center derivatives. These assertions hold with any finite extra center derivatives. They prove in particular that a remainder at weight $a$ maps under the difference to $\mathcal Y_{a+\sigma}$ locally on the small end. Homogeneity of each Taylor term gives the displayed powers and a polynomial in $\partial_t$ in the weak sense, including derivatives falling on the powers.

To handle deletion in (9), the new internal coordinates form a fixed surjective linear projection of the old ones. On $|y|\asymp h$, a remainder of positive weight $M'$ in $m'$ surviving variables has squared integral bounded by $C h^{m-m'}\sum_{\ell\lesssim h}\ell^{m'+2M'}$ over dyadic $\ell$, hence by $C h^{m+2M'}$. Bounds uniform in the displaced centers follow by taking additional center derivatives and using Sobolev embedding in those variables. Nonnegative-degree terms with log factors lift in the same way, becoming angular $L^2$ data on annuli. This last assertion also follows by polar coordinates and integrating $s^{m'-1+2\Re\lambda}(1+|\log s|^j)^2$ near zero. Center translations and the smooth covariance are Taylor expanded to any required order. Use extra margin in $M'$ for summability. Multiplication by $r^\gamma$ adds the forcing shift.

Finally, after cutoff, start on a sufficiently negative regular weight. Indeed the local physical energy controls the annular cylindrical derivative norm squared with conversion factor $h^{\gamma-m}$, and the $L^2$ factor is $h^{-m}$. Thus any $a<-m/2$ suffices for all center derivatives on smaller tubes. Rewrite the equation with $P(\partial_t)$ on the left. Move the weight right by less than $\sigma$ at each step. Known terms on the right below the new weight have the explicit polynomial particulars of Section 1.3. Subtract these with cutoff. For clarity, when an expansion up to weight $a$ has already been subtracted, its equation has a right-hand side in $\mathcal Y_a$. Consequently any explicit terms of degree below $a$ in that right-hand side cancel, by uniqueness of finite exponential polynomials tested on translated log intervals. Newly subtracted particulars of degree above $a$ belong on the initial line. Equation (8) supplies just the new homogeneous terms and the higher-weight error. Choose all intermediate lines off the poles and generated degrees. The procedure takes finitely many steps up to any finite target, even allowing the loss of two center derivatives per step. The estimates are continuous in all data norms used, with local cutoff losses. Boundedness of the original correlation eliminates negative degrees and unbounded degree-zero polynomials as in Section 1.4. The remaining degree-zero term is constant in normal angles by that section. This proves (10).

