# Two inequalities on the entire compact domain

The only computer-assisted estimates in [the main proof](proof.md) are (8). This file specifies the exact finite certificate. Both checks use the same rational data and mathematical statement. They use different computations and neither imports the other.

## Data and normalization

Let $x\in[0,1]$, $u=2x-1$ and let $\phi,\theta$ range over the circles. Write $P_j(t)=\cos(jt)$ for $j\ge0$ and $P_j(t)=\sin(|j|t)$ for $j<0$. Load [coeffs.json](coeffs.json) with $H=10^6$. Each row $[i,j,k,v]$ contributes $(v/H)R_i P_j(\phi)P_k(\theta)$. Sum the rows of each array.

* For $F$, $R_0=1$ occurs only with $j=k=0$. For $i=1,\dots,4$ put $R_i=xu^{i-1}$.
* For $G$, $R_i=u^i$ for $0\le i\le3$.
* The two integers in the odd array give $O(u)=(v_0 u+v_1u^3)/H$.

Set $\gamma=4/5$ and use $\mathcal A$ from (5). The two target quantities after subtraction of the claimed margin are
$$
 Q=\frac{\mathcal A F+2x(\sin\theta-\gamma)F+2\gamma x}{x}-\frac1{100},\qquad
 W=F+\mathcal A G+O(u)-1-\frac1{100}.
$$
The numerator in the fraction is divisible by $x$, since $F$ is constant at $x=0$ and the radial speed contains that factor. Use the polynomial extension at $x=0$. It suffices to certify $Q,W>0$.

Write $c,s$ for the cosine and sine of $\phi$ and $a,b$ for those of $\theta$. On each circle use the parametrization
$$
 (C,S)=\frac{(1-v^2,\,2v)}{1+v^2},\qquad 0\le v\le1,
$$
followed by any of four quarter-turn rotations. This covers the entire circle including the seams. Take all 16 pairs of quadrants. Multiplication by the appropriate powers of the two positive denominators clears the fractions. The radial degrees are at most four. Indeed $\mathcal A$ increases that degree by at most one, and for $F$ its output is divided by $x$. The angular orders are at most $(3,2)$ for $Q$ and $(3,3)$ for $W$ since the input orders are $(2,1)$ and $(2,2)$ respectively and each speed increases either order by at most one. Thus powers $(3,3)$ suffice for both and the cleared degrees are bounded by $(4,6,6)$.

## Direct expansion

[check.py](check.py) constructs $5H Q$ and $5H W$ in the five formal variables $x,c,s,a,b$ using integer arithmetic. It differentiates in the angles with $-s\partial_c+c\partial_s$ and $-b\partial_a+a\partial_b$, and checks the division by $x$ exactly. The minimal clearing powers are determined by the monomials. On each of the 16 cubes, pass along each axis from power coefficients $a_j$ to Bernstein coefficients of degree $d$,
$$
 B_i=\sum_{j=0}^i a_j\binom{i}{j}/\binom{d}{j}.
$$
All entries share a common positive multiplier in the integer implementation. Strict positivity of all tensor coefficients suffices since the basis is nonnegative and sums to one. Otherwise bisect one coordinate at its midpoint, alternating axes cyclically. The two de Casteljau arrays are scaled by $2^d$ to keep integers. No branch is discarded. The check aborts on exceeding its depth limit.

[Recorded output](certificate.txt) gives 445 positive boxes for $Q$ at degrees $(4,6,4)$ and 570 for $W$ at degrees $(4,6,6)$. The largest binary depths are 10 and 9.

## Separate reconstruction by interpolation

[audit.py](audit.py) forms the two angular velocities by differencing the three site velocities. It differentiates the harmonics by $P'_j=-jP_{-j}$, $P''_j=-j^2P_j$. For each pair of quadrants evaluate at $x=X/6$ for $X=1,\ldots,5$ and the two arc parameters $p/8,q/8$ for $p,q=1,\ldots,7$. Multiply each value by
$$
 5H\,6^4(64+p^2)^3(64+q^2)^3.
$$
This gives integer evaluations of fixed cleared polynomials up to constant positive factors. Tensor Lagrange interpolation on those nodes determines each polynomial identically by the degree bounds above. Each one-axis interpolation is scaled by $d!$. The nodes need never include $x=0$.

For a polynomial $P$ on a unit interval form $(1+r)^d P(r/(1+r))$. All-positive coefficients imply positivity on the closed interval including the right endpoint by the leading coefficient. Apply this in each variable. To subdivide at the midpoint, transform the nonnegative variable by $r\mapsto r/(2+r)$ with multiplier $(2+r)^d$ for the left half and $r\mapsto1+2r$ for the right half. This corresponds to affine bisection of the original variable. The axis order differs from that in the first computation.

[Recorded output](audit-output.txt) gives 659 and 576 positive boxes with largest binary depths 11 and 9. The two proofs cover the continuum. The floating-point optimization used for discovery is unnecessary for either one.
