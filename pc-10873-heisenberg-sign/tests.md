# Examples and verification

Run [check.py](check.py) with Python and NumPy. The [output](checks.txt) combines rational graph computations, exact sphere integrals and a separate floating-point test. Only the [proof](proof.md) addresses arbitrary graphs.

## One vanishing order

Use the two diagonals of a unit square with four nearest-neighbor edges. Cyclically the grounded potentials are $(1/2,0,-1/2,0)$ and $(0,1/2,0,-1/2)$. The Gaussian contribution vanishes and (7) gives $1/4$ at order $K^{-3}$.

There is also a direct integration. With one diagonal alignment $x$, each of the other two tips is conditionally independent in a field of magnitude $z=K\sqrt{2+2x}$. The weight for $x$ is proportional to $J(x)^2$ with $J(x)=\sinh(z)/z$. The other diagonal has conditional mean
$$
                         M(x)=(\coth z-1/z)^2.
$$
Thus the covariance is that of $x,M(x)$ with this weight on $[-1,1]$. Under normalization $K(1-x)$ tends to a mean-one exponential in all fixed moments by endpoint Laplace asymptotics. Near $x=1$, $M'(1)\sim1/(4K)$ and $M''=O(K^{-1})$. This gives the same leading term.

## Two vanishing orders

Take two unit squares in the planes of heights $0,l$ in the cubic lattice, $l\ge2$, and join the $(0,0)$ corners and the $(1,1)$ corners by two vertical columns of length $l$. Keep exactly those vertices with all induced nearest-neighbor interactions. Observe the opposite $(1,0),(0,1)$ tips of each end square. Each dipole is supported on its tips with values $1/2,-1/2$. The supports are disjoint and nonadjacent, so both (5) and (7) vanish. For $l=1$ the induced graph includes extra interactions. That cube is excluded from this test.

Integrating the tips separately gives the same function $M$ of the remaining diagonal at each end. Its defect has effective quadratic response $1/4$ at order $K^{-2}$ by the derivative above or by (8). Each end offers two length-two paths in parallel, with equivalent resistance one. The magnitude of the unit-current voltage transfer between the two remaining diagonals is $1/(2l+2)$ by dividing the current around the loop. Thus the covariance begins with
$$
                     \frac{1}{16(2l+2)^2 K^4}.
$$

For a separate quadrature check, let $b_n$ be the integral of $P_n(x)J(x)^2$ against $dx/2$, where $P_n$ is the Legendre polynomial, and $g_n$ the corresponding coefficient of $e^{K(x-1)}$. By the spherical harmonic addition formula, composing the end kernels and the two columns round the loop gives partition sum proportional to
$$
                         \sum_n(2n+1)b_n^2 g_n^{2l}.
$$
Inserting $M$ minus its single-end mean into one or both $b_n$ integrals yields centered first and joint moments. Subtract the product of the first moments to get the covariance. Overall rescalings of each kernel cancel. The code compares 240 and 320 Gauss–Legendre nodes with harmonic cutoff half the node count. At $K=180$ the ratios to the asymptotic predictions differ from one by less than 1.1 percent for the square and $l=2,3,4,5$. This is numerical evidence, without a rigorous quadrature error bound.

## Block and product tests

A three-vertex path with its two adjacent overlaps has zero covariance at every coupling by conditioning on the middle spin. Strictness requires some common block. In the two-column family the code compares 14,370 pairs in both orders, checks the reduction to the boundary at delays at least two and performs 2,178 stability tests with added weight $3/7$. On the graph with $l=2$, six extra leaves, a triangle on a leaf and a two-edge tail, the code compares the recursive test with the block-path prediction for all 17,955 distinct comparisons of two different pairs. It distinguishes delays zero, one, two and infinity by exact rational linear algebra.

For a monomial illustration on the two-column family, raising the first tip overlap to the third power and the second to the fifth gives coefficient $15/[16(2l+2)^2]$ at order $K^{-4}$ by the mixed-cumulant rule. The multiplicity arises because every one of the fifteen cross pairs is minimal.

Finally the code contracts sphere moments exactly for every pair with replacement of even-degree-at-each-vertex monomials of two through four edges on four independent spins. It tests for a mixed cycle by deleting a vertex and looking for a path between opposite-color neighbors, allowing identical neighbors. There are 180 zero and 415 strictly positive covariances, consistent with the test in Section 8.

## Two additional tests for the uniform extension

The unit complete bipartite graph with parts of sizes two and four is a balanced example in [Chen, Section 3](https://github.com/bochencs/frontier-p64-on-griffiths2/blob/f8272110b30bd4b579c2c8b46c9aa0ce20e94dfc/Proof.md). Take two disjoint tip pairs in the part of size four. Both early coefficients vanish. Conditional on the two hubs, the tips are independent. The covariance is exactly the variance of $M(x)$ with weight $J(x)^4$ in the notation above. Now $K(1-x)$ tends to an exponential of rate two, giving the coefficient $1/64$ at order $K^{-4}$. This example is a direct check on a failure of the strict cubic hypothesis.

For (U7)–(U8) of [the uniform proof](uniform.md), let one edge of a triangle carry physical coupling $K$ with the third vertex isolated. Give the two remaining edges red and blue even powers $p=2K,q=K^2$, at even integers $K$. The forest prediction for the ratio of the joint moment to the product of the separate ones is asymptotic to $Kpq/(Kp+Kq+pq)$. A separate harmonic calculation uses the normalized Legendre moments of $x^p$. They start at one, vanish at odd indices, and consecutive even-index ratios are $(p-n)/(p+n+3)$ by integrating the Rodrigues formula. Multiply the two sequences and the normalized moments of $e^{Kx}$, then sum with multiplicity $2n+1$. The code uses a cutoff of 160 and 320 quadrature nodes for the last moments. It also computes 4,096 exact spanning-forest determinant comparisons for two physical edges and two lists on six possible extra edges. The determinant inequality is tested when ranks add. The other cases are classified by rank, without an inference about the sign at those finite weights.

## Arbitrarily many zero coefficients on finite graphs

Use $m+1$ layers indexed from $0$ to $m$, each with two spins. Place all four unit interactions between consecutive layers, with no others. Observe the intra-layer overlaps $x_0,x_m$. This is a stress test for the graph extension. No embedding into a hypercubic lattice is assumed.

A dipole in a layer has support confined to it. More generally when the growing set consists of layers zero through $j<m$, all later potentials are constant beyond that set, since those layers attach symmetrically to the two spins in layer $j$. In fact setting them all equal to the average of the two boundary potentials solves the exterior equations. Both vertices of layer $j$ belong to the grounded support by the within-layer dipole. Thus each expansion adds exactly one layer. The first failed test has index $m$.

Here is a direct calculation without the delay recursion. The sum of the two spins in layer $i$ has length $l_i=\sqrt{2+2x_i}$ and independent uniform direction under the product reference law. Integrating directions from one end yields the scalar chain with uniform single-site reference on $[-1,1]$ and kernels $\sinh(Kl_i l_{i+1})/(Kl_i l_{i+1})$. In fact each kernel has nonnegative two-by-two minors on increasing arguments by its series of positive multiples of $l_i^{2r}l_{i+1}^{2r}$ and expansion of a minor in pairs of exponents. Thus conditional transitions preserve increasing functions by the two-point covariance identity, and the two end coordinates have nonnegative covariance at every $K$.

For the leading order put $y_i=K(1-x_i)$. At large $K$ the limiting $y_i$ are independent exponentials with rates $d_i$ equal to one at the two ends and two in the interior. Indeed
$$
 K l_i l_{i+1}=4K-y_i-y_{i+1}
   +K^{-1}\big(y_i y_{i+1}/4-(y_i^2+y_{i+1}^2)/8\big)+O(K^{-2})
$$
for fixed scaled coordinates. The log denominator contributes only separate one-site terms. Conditional on $y_i=u$ the conditional expectation of $y_{i+1}$, including the rest of the chain, has its first nonconstant part $u/(4 K d_{i+1}^2)$. This follows by differentiating the tilt $u y_{i+1}/(4K)$ under the limiting exponential law. The integrated future contributes only a factor in $y_{i+1}$, independent of $u$. Every higher polynomial in $y_{i+1}$ also has constant leading conditional expectation. Consequently each conditional step multiplies the leading nonconstant linear coefficient by $1/(4 K d_{i+1}^2)$. These finite expansions can be taken to order $m+1$ on logarithmically growing boxes. The loss of exponent $K(4-l_i l_{i+1})\ge y_i+y_{i+1}$ and $\sinh z/z\le e^z$ bound the excluded tails after polynomial normalization. For a conditional expansion factor out the fixed input contribution $e^{-u}$ first. Taking sufficiently many Taylor terms absorbs the logarithmic factors in the remainders. Taking the final covariance with $y_0$ and undoing the scaling gives
$$
              \operatorname{Cov}(x_0,x_m)\sim 4^{1-2m}K^{-2-m}.
$$
The program checks delays one through nine exactly and directly integrates the scalar chain for five of them at $K=100$. Subtracting a constant from the propagated conditional expectation at every step avoids differencing nearly equal final moments.
