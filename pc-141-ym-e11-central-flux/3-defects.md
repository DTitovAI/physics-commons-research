# 3. How unlikely can the flat sector be?

Let the four-torus have $V$ sites. Allow now every $K$-valued face marking, with no cube constraints. For fixed cover links and Wilson weight
$$
 W(g)=\exp(\beta f(g)),\qquad f(g)=\operatorname{Re}\operatorname{Tr}\rho(g)/d,\qquad \beta\ge0 ,
$$
$\rho$ is a $d$-dimensional continuous unitary representation. Draw marks independently at different faces with conditional probabilities
$$
 p_p(z)=\frac{W(zU_p)}{\sum_{y\in K}W(yU_p)}.
$$
In the joint model with density proportional to $\prod_p W(b_pU_p)$, summing marks gives the plaquette weight $\bar W(g)=q^{-1}\sum_z W(zg)$ on the quotient, up to constants. Conditioning the joint model on all cubes being flat gives **exactly** $\mu_f$ of Part 1 for quotient-link observables. In general $\bar W$ is not a prescribed Wilson weight on the quotient.

## Theorem 4. Uniform obstruction in the auxiliary variables

Put
$$
 S(\beta)=\sum_{z\in K}\exp[-\beta(1-f(z))],\qquad r=3(V-1).
$$
For every fixed link configuration the number of violated cube equations stochastically dominates $\mathrm{Binomial}(r,1-S^{-1})$. In particular
$$
 \mathbb P(db=1\mid U)\le S^{-3(V-1)}.                             \tag{6}
$$
This holds also for any prescribed cube right hand side (count disagreements with it). It applies independently of the link marginal when the conditional mark probabilities are as above. The statement identifying the conditioned link measure, however, uses the specified joint model.

**One face.** For any unitary $U'=\rho(g)$ and central $Z=\rho(z)$,
$$
 \frac{f(zg)+f(z^{-1}g)}2-f(g)
 =-\frac1d\operatorname{Re}\operatorname{Tr}[(I-(Z+Z^*)/2)U']
 \ge -(1-f(z)).
$$
The matrix in parentheses is positive semidefinite and the real part of a unitary is at most the identity. Thus pairing $z$ with $z^{-1}$ and using the arithmetic-geometric mean gives $\sum_z W(zg)\ge S W(g)$, also for self-inverse $z$. Apply this with any shifted $g$ to see $\max_z p_p(z)\le S^{-1}$. Equality holds at identity curvature for the identity mark.

**A triangular set of cubes.** A $k$-cell on a rectangular periodic grid is specified by a base vertex and $k$ increasing directions. For $k$-cochains select some $(k+1)$-cells, each with one fresh boundary $k$-cell as pivot, ordered so every other boundary cell is either a nonpivot or an earlier pivot. Each pivot has incidence $+1$ or $-1$. Here is a construction independent of the coefficient group. In $n$ dimensions with last length $L$ and base size $V'$:

1. Use the construction in the slice at last coordinate zero on tangential cells of degree $k$.
2. In order $j=0,\ldots,L-2$, take each vertical prism over each tangential $k$-cell between slices $j,j+1$. Its pivot is the top face. Its vertical faces have deliberately been left free off the final seam.
3. If $k>0$, on the closing seam take the prisms over the equations of the base construction for degree $k-1$. Their vertical pivots are prisms over that construction's pivots. Both tangential faces are already known. If $k=0$, omit this step.

The procedure stops with no cells when $n\le k$. The pivot count is
$$
 r(n,k)=r(n-1,k)+(L-1){n-1\choose k}V'+r(n-1,k-1),
$$
with the final term zero at $k=0$. Hence $r(n,k)={n-1\choose k}(LV'-1)$ for $0\le k<n$ by induction (use zero for out-of-range binomials). In particular $r(4,2)=3(V-1)$. The construction uses no division and works for every finite abelian $K$.

Reveal the nonpivots first. At each step a single value of the new mark satisfies the chosen equation. Its conditional probability is at most $S^{-1}$ by independence. For example, generate each pivot with a fresh uniform random variable, placing the satisfying value first on the unit interval. Each time that variable exceeds $S^{-1}$ a failure is certain. This couples the failures from below to the claimed independent Bernoulli trials. All other cubes can only add failures.

## The SU(3) scale

For the defining representation and $K=\mathbb Z_3$, $S=1+2e^{-3\beta/2}$. At identity links the event that all $6V$ marks equal one is flat. Consequently
$$
 S^{-6V}\le \sup_U\mathbb P(db=1\mid U)\le S^{-3(V-1)}.               \tag{7}
$$
Thus along sequences with $V\to\infty$ the supremum tends to zero exactly when $V e^{-3\beta/2}\to\infty$, and tends to one exactly when $V e^{-3\beta/2}\to0$. In particular $\beta\le(2/3-\epsilon)\log V$ for fixed $0<\epsilon<2/3$ forces flatness probability to vanish uniformly. This is a scale for the supremum, not a critical coupling of Yang–Mills. No physical running law is assumed. The sup lower bound is not a lower bound at typical links.

For the specified joint measure and its flat conditioning, total variation distance on **links and marks** equals one minus the flat probability by conditioning. In the vanishing regime this tends to one. A projection to local link observables can reduce that distance arbitrarily. For example at $\beta=0$ the links are independent of the marks, so all link expectations coincide exactly while the flat probability is $q^{-3(V-1)}$. For the latter count, the image of $d$ on links has size $q^{4V}/q^{V-1+4}$ by the vertex gradients and four independent one-cycle values of closed links. Multiply by $q^6$ for closed faces, then divide by $q^{6V}$.

## Why an adjoint action requires another comparison

For $u=\operatorname{Tr}_{3}g/3$ and $e_z=1-\operatorname{Re}(zu)$ one has
$$
 1-\frac{\chi_{\rm adj}(g)}8
   =\frac98(1-|u|^2)
   =\frac94 e_z-\frac98|1-zu|^2 .
$$
Indeed conjugation on $3$ by $3$ matrices splits off the scalar matrix, giving $\chi_{\rm adj}=9|u|^2-1$. At the illustrative coefficient $4\beta/9$ the ratio of the adjoint weight to $\exp(-\beta e_z)$ is $\exp(\beta|1-zu|^2/2)$. This does not give proportionality after summing over $z$. For instance near zero trace, $\sum_z\exp(\beta\operatorname{Re}(zu))$ has a nonzero cubic term proportional to $\beta^3\operatorname{Re}(u^3)$ for $\beta>0$, absent from a weight depending only on $|u|^2$. Traces fill a neighborhood of zero by the two diagonal angles at eigenvalues $1,e^{2\pi i/3},e^{-2\pi i/3}$ (the two tangent directions are real-linearly independent). The coefficient example is a bare quadratic match only. Neither it nor (7) fixes a matched continuum trajectory.
