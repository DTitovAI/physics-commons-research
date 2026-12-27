# No finite parameter space suffices in a codimension-four class of sphere flows

Denis Titov · PC-14976

## 1. Statement and quantifiers

Write $X=C^3(TS^2)$ for the real Banach space of $C^3$ sections, with its usual norm. The answer to [PC-14976](https://openrsi.foundation/openrsi-physics/commons/p/PC-014976/) is **no**.

**Theorem.** There is a nonempty Banach submanifold $M\subset X$ of codimension four such that every $v\in M$ has exactly two equilibria and admits no finite-dimensional versal unfolding. More precisely, for every finite $k\ge1$ there is a single germ $U:(\mathbb R^{k+1},0)\to(X,v)$, smooth as a Banach-valued map, for which no continuous parameter map to any $k$-parameter family reproduces its oriented orbit portraits. One may take $U$ in $M$. The obstruction already occurs on a sequence of parameter spheres where each field has finitely many periodic orbits.

[Kudryashov and Goncharuk, November 2020, last slide](https://people.tamu.edu/~natasha_goncharuk/2020_Nov18.pdf#page=41) already announced a nonversality example. Their related article notes an idea for a counterexample. No priority over that announcement is claimed here. The argument below specifies the constraints, constructs a single test germ at each dimension, and works even when tests must stay in the constrained patch.

This addresses the finite-codimension Banach question in [Ilyashenko, Kudryashov and Schurov, §5.2, Problem 1](https://arxiv.org/pdf/1506.06797#page=36) with the continuous-map meaning of versality in [Goncharuk and Kudryashov, §5.3](https://arxiv.org/pdf/2003.01269#page=24). In particular the testing families are jointly $C^3$. The proof uses the ambient finite differentiability essentially. It makes no claim about the specified hyperbolic polycycle stratum in the separate six-parameter conjecture or about analytic or infinite-jet versions.

## 2. A parameter obstruction at the level of germs

Suppose that for each $\epsilon>0$ one can construct a smooth family $W(y)$, $|y|<2$ in $\mathbb R^{k+1}$, with
$$
 \sup_{|y|\le 3/2}\|\partial_y^\alpha(W(y)-v)\|_X<\epsilon
 \quad (|\alpha|\le k+3)
$$
and with $W(y)-v$ affine in $y$. Suppose the number of periodic orbits at $|y|=1$ is
$$
 C+\sum_{i=0}^k 2^i (1+\operatorname{sgn} y_i),\qquad \operatorname{sgn}0=0,                    \tag{1}
$$
where the finite integer $C$ is independent of $y$ but may depend on the construction. The same argument works for counts of equilibria. The counts at $y$ and $-y$ differ. Indeed the largest nonzero signed power of two dominates all smaller ones together.

Choose such $W_j$ with $\epsilon=2^{-j^2}$ for large integers $j$. In parameter space let $b_j=2^{-j}e_1$ for a fixed unit vector and $s_j=2^{-j-4}$. On the pairwise disjoint balls $|b-b_j|<3s_j/2$ use
$$
 U(b)=v+\chi(y)(W_j(y)-v),\qquad y=(b-b_j)/s_j,
$$
with a smooth cutoff equal to one on $|y|\le1$ and supported in $|y|<3/2$. Set $U=v$ elsewhere. Each parameter derivative of order $m$ of $U-v$ on the $j$th ball is bounded in $X$ by $C_m s_j^{-m}2^{-j^2}$, using affinity also for the higher orders. These bounds vanish faster than any power of $|b|$ there. Successive difference quotients at zero give the smooth extension with all positive derivatives zero.

For any proposed continuous parameter map $h$ into $\mathbb R^k$ on a neighborhood of zero, an entire sphere $b_j+s_j S^k$ lies inside the neighborhood where the required equivalences would hold. Apply [Borsuk–Ulam](https://ocw.mit.edu/courses/18-156-projection-theory-spring-2025/mit18_156s25_lec08_1080p_transcript.pdf#page=10) to $y\mapsto h(b_j+s_jy)$. Two antipodes would be represented by the very same field. A homeomorphism taking oriented trajectories to trajectories preserves the number of periodic orbits (and of point orbits), contradicting (1). This uses no regularity, injectivity or dimension estimate for an orbit-space quotient.

## 3. Four independent conditions

Fix a point $p$ and coordinates near it. Impose $v(p)=0$ and $\operatorname{tr}Dv(p)=0$ with $\det Dv(p)>0$. These are three scalar equations with independent differentials. Work locally near the linear part $J(x,y)=(-y,x)$. A linear coordinate change smooth in the matrix brings it to $\omega J$, $\omega>0$, by using a vector and its image divided by $\omega$ as a basis. In a complex coordinate use polynomial changes tangent to the identity to write
$$
 \dot z=i\omega z+c z^2\bar z+R(z),\qquad
 D^\ell R(z)=o(|z|^{3-\ell}),\quad 0\le\ell\le3.                    \tag{2}
$$
Indeed at each of degrees two and three the homological multiplier for $z^a\bar z^b$ in the complex equation is $i\omega(a-b-1)$ up to sign. All quadratic coefficients can be killed, and the only cubic term left has $(a,b)=(2,1)$. Take zero resonant coordinate change and conjugate the second equation. Taylor's formula gives the derivative estimates. All these operations on jets are smooth. Set $\Re c=0$ as the fourth equation. Adding a cutoff times $z|z|^2$ in these coordinates changes that coefficient at speed one without changing the preceding data. Arbitrary finite jets through degree three are realized by cutoff polynomials. Thus these equations give a split submanifold by the implicit function theorem.

Choose an open patch of this submanifold with the following simple global geometry. A model in the north chart is $\dot z=(i+|z|^4)z$ on a small disk. Extend it on the punctured sphere by increasing colatitude and smoothly interpolating the angular speed, ending at a hyperbolic sink at the south pole. For example use stereographic polar coordinates from the south, smoothly changing the positive logarithmic radial speed to $1$ and the angular speed to $0$ before infinity. A sufficiently close field in the patch has only $p$ and a sink. In coordinates (2) there is a small fixed circle of radius $R_0$ with outward crossing, positive angular speed throughout the punctured disk and no periodic orbits outside. To check openness, the coordinate changes stay close to the identity, the angular speed near zero stays positive by the linear term, and on a compact outer annulus the original radial coordinate still increases strictly. Near the sink use a strictly contracting disk about its continuation. These properties persist by shrinking the patch. We use this patch as $M$.

## 4. Replacing the high-order remainder

Fix any $v\in M$ and its chart (2), with $c=i\beta$. Choose $r>0$ small. Inside $|z|\le2r$ replace the equation by
$$
 \dot z=i(\omega+\beta |z|^2)z+|z|^4z.
$$
Interpolate by a rescaled smooth cutoff to (2) by $3r$. The difference is $o(1)$ in $C^3$: each term with $j$ derivatives on the cutoff and $\ell-j$ on the remainder is $O(r^{-j})o(r^{3-\ell+j})$ for $\ell\le3$. The order-five radial term costs $O(r^2)$. Coordinate changes are fixed here. The third jet has not changed. Angular speed stays positive. The circle $|z|=2r$ is crossed strictly outwards.

We can ensure finitely many cycles outside this last circle by an arbitrarily small additional perturbation. On $2r<|z|<R_0$ add $\tau\psi(|z|)z$ with $\psi$ smooth, positive on this open annulus and extended by zero with flat endpoints. Any periodic orbit there must stay strictly inside the annulus by the two outward boundaries. With angle as independent variable its radial equation has the form
$$
 d\rho/d\theta = F(\rho,\theta)+\tau G(\rho,\theta),\qquad G>0.
$$
A periodic orbit is a one-turn fixed point by uniqueness and monotonicity of the scalar return map. On the open set of initial radii and parameters whose full turn stays in the open annulus the displacement has strictly positive $\tau$ derivative, by variation of constants (an integral of $G$ with a positive factor). Hence its zeros form a $C^1$ curve, locally a graph of $\tau$ over the initial radius. Choose arbitrarily small $\tau$ that is a regular value of the projection of this curve to the parameter line, by the one-dimensional Sard theorem. All fixed points are isolated. For this fixed $\tau$, in collars of both boundary circles radial velocity is strictly positive. The extrema of a periodic radius avoid those collars, so fixed points lie in a compact subset of the return domain by continuous dependence. There are only finitely many. The exterior contributes a constant $C$ and stays unchanged in the following construction.

## 5. Encoding all directions, including ties

Take $2^{k+1}-1$ disjoint closed subintervals in $(1/2,1)$ in the scaled radial variable $s=|z|/r$. Assign $2^i$ to each $i=0,\dots,k$. On each assigned interval take its affine coordinate $u\in[-1,1]$ and a smooth cutoff $0\le\zeta\le1$ supported in $(-1,1)$ and equal to one on $[-1/2,1/2]$. In the model multiply the radial term $|z|^4 z$ by the function
$$
  1-\zeta(u)+\zeta(u)(u^2-y_i/16)
$$
there and by one elsewhere. For $|y|<2$ this is strictly positive for $|u|\ge1/2$. In the core there are respectively zero, one, or two distinct roots for $y_i<0$, $y_i=0$, or $y_i>0$. Each root gives exactly one circle orbit. Between roots the radius is strictly monotone. The angular velocity precludes new equilibria. No orbit crosses an invariant circle, and no periodic orbit can cross the outward boundary to return.

This gives (1). The scaled perturbations and their first $y$ derivatives in $C^3$ are bounded by $C_k r^2$ by rescaling the spatial annulus, and all higher $y$ derivatives vanish. Choose $r$ and then the exterior perturbation separately for each required accuracy. The resulting family is affine in $y$. Every field and every cutoff interpolation in §2 has the original third jet at $p$ and remains in the chosen patch for large $j$. This proves the theorem.

## 6. Independent check using only equilibrium counts

Here is a second counterexample to the same question with simpler geometry and larger codimension. The closed linear kernel of the third jet at $p$ has codimension $2(1+2+3+4)=20$. For any field in this kernel replace it in a radius-$r$ coordinate disk by the constant $(r^4,0)$, cutting off by $2r$. The same Taylor estimate gives convergence in $C^3$. Outside the half-radius disk make an arbitrarily small perturbation to leave just finitely many transverse zeros there. For detail, leave the inner disk through radius $3r/4$ fixed, protect a nonzero collar out to $7r/8$ by smallness and span each tangent space beyond the collar by finitely many bump-supported vector fields. In the perturbation coefficients the evaluation is a submersion there. Sard applied to the projection of the zero manifold gives regular choices arbitrarily close to zero. Compactness gives finiteness.

In $2^{k+1}-1$ disjoint subdisks of the half-radius disk place the same groups as in §5. In coordinates $(u,w)$ of each unit subdisk multiply $r^4$ by the vector
$$
 (1-\zeta+\zeta(u^2-y_i/16),\ \zeta w)
$$
where $\zeta$ is one on the half disk and supported in the open unit disk. A zero requires $\zeta>0$ and $w=0$, then $|u|<1/2$, giving exactly the same counts as before. The change and first parameter derivatives cost $O_k(r)$ in $C^3$. Section 2 applies with equilibrium counts. These test families may leave the jet kernel, as allowed in the question. Sections 3–5 avoid even that freedom.

The two proofs exploit arbitrary finite-dimensional testing families and finite spatial regularity. They require neither a trajectory matching chosen continuously in the base nor a common radius of agreement for different testing families.
