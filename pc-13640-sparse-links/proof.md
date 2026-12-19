# PC-13640 · A single intermediate angle for sparse rank-two links

Extension of [issue 3957](https://github.com/OpenRSI-Foundation/physics-commons/issues/3957), whose [tree theorem](https://github.com/DTitovAI/physics-commons-research/blob/f85a5cb3772f7ff418ec7b915fb08d539492b1a8/pc-13640-rotors-and-pairs/trees.md) assumed rank at most one on each link.

## Statement

On a finite forest put a pair $u_i,v_i$ of independent uniform reference spins in $S^3$ at vertex $i$. Write $x_i=u_i\cdot v_i$. Give the system log weight
$$
 \sum_i h_i x_i+\sum_{ij}\sum_{\alpha,\gamma=1}^2
 (C_{ij})_{\alpha\gamma}\,s_{i,\alpha}\cdot s_{j,\gamma},
 \qquad (s_{i,1},s_{i,2})=(u_i,v_i).
$$
All entries and $h_i$ are finite and nonnegative. Suppose **each** link matrix has rank at most one **or** has at least one zero entry. These types may be mixed on the same forest. For all independent choices of the two nonnegative integer exponent lists, including shared support,
$$
                    {\rm Cov}(x^p,x^q)\ge0.
$$
The temperature is absorbed in the coefficients. An example outside the earlier rank-one condition is a branching tree using the matrix $((2,1),(0,3))$ on every link. The determinant is six. No restriction on the number of branches is necessary. On each link with a missing entry, choose one zero and relabel as in Section 1. Both monomials may also contain arbitrary powers of the physical overlap at the diagonally opposite entry, denoted by $z$ in (1), independently on every such link. There is no conclusion here for all graph geometries or arbitrary choices of observable pairs.

## 1. Angular reduction

Condition on all internal overlaps under the reference law. The orientations of the ordered pairs are independent. Integrating leaf orientations successively yields one kernel on the two angles per edge, because after integrating a leaf, rotational invariance makes the output independent of the parent orientation at its fixed angle. A zero entry on an edge can always be moved to the bottom left by a row and a column permutation. The labels on neighboring edges need not be permuted since the integrated kernel only depends on the internal angles. More explicitly, one may insert any bounded function of the chosen intermediate overlap separately at each sparse link before performing leaf integration. This gives the joint law of those physical overlaps and the internal ones, even if their defining spin labels intersect.

For a matrix $((a,c),(0,b))$ use parent spins $u,v$ and child spins $u',v'$ with internal overlaps $x,y$. The exponent is
$$
                 a u\cdot u'+b v\cdot v'+c u\cdot v'.
$$
Set $z=u\cdot v'$ and let $\nu$ be the cosine law of two independent uniform spins in $S^3$. With
$$
 K_k(x,z)=e^{kxz}\phi(k\sqrt{1-x^2}\sqrt{1-z^2}),
 \qquad \phi(t)=\sinh(t)/t,\quad \phi(0)=1,
$$
the edge kernel is exactly
$$
                \int K_b(x,z)e^{cz}K_a(z,y)\,\nu(dz).                 \tag{1}
$$
Indeed conditional on $v'$ the projection of the component of $u'$ perpendicular to $v'$ uses a uniform unit vector in three dimensions, whose scalar projection on a unit axis is uniform on $[-1,1]$. This gives $K_a$. Conditional on $z$, integrating the direction of $v'$ perpendicular to $u$ gives $K_b$ by the same argument. The collinear cases hold by continuity. This identity introduces a single scalar variable per sparse link. Any inserted function of $z$ stays inside the integral.

The other type has a nonnegative outer-product decomposition and thus the series from the earlier result,
$$
                 \sum_{n\ge0} c_n L(x)^n M(y)^n,
$$
where $L,M$ are affine with constant at least slope, slope nonnegative, and $c_n$ nonnegative. This follows by expanding the exponential of the dot product of the two combined directions, with squared lengths $L$ and $M$. Identically zero links without any intermediate observation may be dropped. For a zero link with such an observation use (1). Use the sparse representation whenever an intermediate angle is observed. First condition on all these series indices.

## 2. Ferromagnetic signs given the magnitudes

The remaining scalar variables $w_i$, including the auxiliary variables, have a symmetric product base law, nonnegative external fields, factors $K_k$ and univariate factors $(A+B w_i)^n$ with $A\ge B\ge0$. Set $w_i=\epsilon_i r_i$, $0<r_i<1$. Endpoints have zero base mass. At fixed $r$ the signs have an Ising law with pair couplings $k r_i r_j$ and fields
$$
        H_i(r_i)=h_i r_i+\sum n\,\operatorname{arctanh}(B r_i/A).
$$
Here $h_i$ for an auxiliary site denotes the coefficient $c$ in (1). These coefficients and their first partial derivatives are nonnegative.

For completeness, sign products in this Ising measure have nonnegative means and pairwise nonnegative covariances. Expand the exponential with nonnegative coefficients and sum over fair reference signs for the first assertion. For covariance take two independent copies $\epsilon,\epsilon'$ and average one half the product of differences of the two observables. Set $s_i=(\epsilon_i+\epsilon'_i)/2$, $d_i=(\epsilon_i-\epsilon'_i)/2$. Each difference is a polynomial with nonnegative coefficients selecting odd numbers of $d$ factors. The joint log weight is a polynomial with nonnegative coefficients since adding the two copies selects even numbers of $d$ factors. Under the fair joint reference law every monomial in $s,d$ has nonnegative expectation by the four equally likely axis values at each site. This proves the assertion. Differentiation now gives monotonicity of sign product expectations in the fields and couplings.

Conditional on $r$, any two power monomials therefore have nonnegative covariance and their means are nonnegative increasing functions of all magnitudes. The latter uses both the direct factors $r_i^{p_i}$ and the monotone sign means.

## 3. The magnitudes are associated

Ignoring one-variable factors, the density of $r$ is proportional to
$$
 Z_{\rm signs}(r)\prod_{ij}\phi(k_{ij}\sqrt{1-r_i^2}\sqrt{1-r_j^2})
$$
over the subdivided sparse links. All different-coordinate mixed derivatives of its logarithm are nonnegative. For $\log Z_{\rm signs}$ the chain rule gives a sum of sign covariances times products of first derivatives of parameters and of sign means times their mixed derivatives. All terms are nonnegative by Section 2 and the explicit forms of the parameters. For a transverse factor use
$$
       \phi(k\sqrt{st})=\sum_{m\ge0} (k^2st)^m/(2m+1)!.
$$
The mixed derivative of its logarithm in $\log s,\log t$ is the variance of $m$ under the normalized summands. Both substitutions $s=1-r_i^2$, $t=1-r_j^2$ are decreasing, preserving the mixed sign.

The elementary association argument applies to this positive density. On compact subintervals of $(0,1)$, condition on the last coordinate. For two ordered values of that coordinate the density ratio of the higher conditional law to the lower is increasing in every remaining coordinate, by the mixed derivatives. Induction using this ratio and the lower conditional law proves that conditional expectations of increasing functions are increasing. Combine conditional covariance and covariance of conditional means, beginning with the elementary one-variable inequality. Remove the subinterval restrictions by bounded convergence, using the original finite weight before splitting into signs. Applying total covariance again proves the power-product inequality at fixed indices.

## 4. Reintroducing the rank-one links

Incrementing an index multiplies the current weight by $L(x)M(y)$, a polynomial with nonnegative coefficients. By Section 3 every power mean increases weakly with this change. For two increments on distinct edges their multiplier polynomials have nonnegative covariance for exactly the same reason. Equivalently the four neighboring normalization constants have nonnegative cross determinant. Multiplication by separate series coefficients preserves this inequality. Thus the index vector is associated, first on a finite box of labels by the same conditioning and likelihood-ratio induction, then in the limit. A final use of total covariance proves the result. All series can be truncated first and the normalized integrals converge since the untruncated weights are bounded for a fixed graph. Conditional means can be signed in a general application of association. Only their monotonicity is needed at this final step.


## Scope in spin dimension

The same covariance conclusion holds in every integer ambient dimension $d\ge 2$. Replace the cosine law by its $d$-dimensional version and $\phi$ by the moment generating function of one coordinate of the uniform law on $S^{d-2}$. For $d=2$ this is $\cosh$. Its power series is even with positive even coefficients, exactly what Section 3 uses. The rank-one expansion likewise uses only the even moments of a coordinate. The [mixture obstruction](mixtures.md) is stated for dimension four.
