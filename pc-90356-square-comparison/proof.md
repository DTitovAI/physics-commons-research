# A square comparison for the nonlinear ring kick with vanishing cubic term

Denis Titov · Independent researcher · [Physics Commons PC-90356](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90356)

## Result

Let $\Omega$ be a bounded open convex planar domain containing zero. Let $u$ solve $-\Delta u=1$ with continuous zero Dirichlet values. Use the normalization $u(0)=1/3$, $\nabla u(0)=0$, $D^2u(0)=-I/2$. Write
$$
 U=12u=4-3|z|^2+\operatorname{Re}P(z),\qquad P(z)=\sum_{n\ge3}c_nz^n.
$$
The analytic completion with $P(0)=0$ exists on the whole domain by simple connectivity. The power series is used only on centered disks inside the domain.

**Theorem.** If $c_3=0$, then
$$
 \sum_{n\ge4} n^2|c_n|^2 < \frac{452}{53}<9,
 \qquad K(r)<\frac{r^2}{4}\sqrt{\frac{452}{477}}\quad (0<r<1).
$$
There is no condition on phases, further coefficients, or boundary regularity. In particular this applies to every centrally symmetric admissible cavity, by uniqueness of the Dirichlet solution. No optimality of the new numerical constant is claimed. The unrestricted case with a cubic term is open here.

The argument extends the rotating triangle and complex-zero test in [Zhang and Cui, proposal, §3](https://github.com/DelicateNorman/wake-kick-bound/blob/a7c8bcca2fb4b9cf0bb0ac77f6db3464d9d4033b/proof.md). The square comparison function is not a monomial. Counting its preimages in a moving disk supplies a coefficient inequality that can be combined with a second-derivative integral.

## 1. The comparison square

Let $R$ be the half-side of the centered, axis-aligned square whose torsion has central value $1/3$, and $Q$ its analytic remainder in the above normalization. Quarter turns force the gradient and anisotropic Hessian to vanish at the center and give $Q(w)=\sum_{j\ge1} q_{4j}w^{4j}$. We use
$$
 1.063<R<1.064,\qquad 0<|q_4|<0.485.                         \tag{1}
$$
Here are details of the constants. On the square of half-side one put $\lambda_j=(j+1/2)\pi$ and
$$
 v(x,y)=\frac{1-x^2}2-\sum_{j\ge0}\frac{2(-1)^j}{\lambda_j^3}
 \frac{\cos(\lambda_j x)\cosh(\lambda_j y)}{\cosh\lambda_j}.
$$
This solves the problem by termwise differentiation in the interior and uniform convergence up to the sides. The coefficients on the horizontal sides are the cosine expansion of $(1-x^2)/2$ by two integrations by parts. Define
$$
 m=v(0,0)=\frac12-\sum_{j\ge0}\frac{2(-1)^j}{\lambda_j^3\cosh\lambda_j},
 \qquad g=\sum_{j\ge0}\frac{(-1)^j\lambda_j}{\cosh\lambda_j}.
$$
Scaling by $R$ gives $R^2=1/(3m)$. Comparing fourth-order terms on the real axis gives $q_4=-g/R^2$. Both alternating sums have decreasing term magnitudes, since $x\tanh x>1$ for $x\ge\pi/2$ in the second sum. Three and four terms bracket their values. The accompanying [rational check](check.py) gives $0.294685<m<0.294686$ and (1), using Machin's formula for $\pi$ and a geometric bound after the degree-72 term in $\cosh$. These loose enclosures suffice.

## 2. A rotating polygon and a complex-zero obstruction

Compare with each rotation of the square. Denote the rotated square by $S$ and its remainder by $Q(e^{i\alpha}z)$, with the angle sign chosen accordingly. On $D=\Omega\cap S$ put $A=P-Q(e^{i\alpha}z)$ and $W=\operatorname{Re} A$. The difference of the two potentials times twelve is $W$. If it vanishes identically, positivity along rays up to the first boundary forces $\Omega=S$. For a rotated square the disk inclusions and coefficient comparison below hold directly. Henceforth exclude all those squares.

The function $A$ vanishes to order at least four at zero. On $\partial D$, $W>0$ exactly on $\partial S\cap\Omega$, by positivity of torsion. Each open side contributes at most one interval by convexity. A vertex inside $\Omega$ would join two consecutive side intervals. Pass to a Riemann map $f$ from the unit disk to $D$ taking zero to zero. It extends homeomorphically to the boundary since $D$ is a bounded convex Jordan domain. The continuous boundary data $w$ of $W\circ f$ are orthogonal to trigonometric polynomials through degree three. Indeed
$$
 A(f(\zeta))=\int\frac{e^{it}+\zeta}{e^{it}-\zeta}\, w(t)\frac{dt}{2\pi},
$$
by harmonic extension and the normalization at zero. Only the real part needs boundary continuity.

There must be four positive intervals separated by negative values. Otherwise group the positive intervals across any gaps of zeros. With $l\le3$ positive groups, choose the $2l$ cyclic transition zeros $t_j$ between the two signs. The product $\pm\prod_j\sin((t-t_j)/2)$ has degree $l$ and agrees in sign with $w$ wherever $w\ne0$, a contradiction. Both signs occur by the zero mean. For four groups the same construction gives a degree-four polynomial $T$ with $Tw\ge0$ and positive integral. This rules out order five. In particular every side meets $\Omega$ and no vertex belongs to $\Omega$. Rotating gives
$$
 \overline{B_R}\subset\Omega\subset B_{\sqrt2 R}
$$
for a nonsquare. For the inner inclusion each support value is strictly above $R$, with a uniform gap by compactness. For a square use $B_R\subset\Omega\subset B_{\sqrt2 R}$.

Also $A$ has no other zero in $D$. If $A(f(a))=0$ for $0<|a|<1$, then $w$ is orthogonal to the real and imaginary parts of the displayed kernel at $a$. Together with the polynomials through degree three they span all real trigonometric polynomials through degree four divided by $|e^{it}-a|^2$. Indeed all nine functions belong to that nine-dimensional space, and the frequency-four coefficient of any nonzero real linear combination of the two kernel parts is nonzero. Testing against $T/|e^{it}-a|^2$ is impossible.

## 3. Analytic selection inside the square

Write $Q(w)=J(w^4)$ on $|w|<R$, so $J'(0)=q_4\ne0$. The preceding exact order for every rotation implies $|c_4|\ne|q_4|$. In fact $|c_4|<|q_4|$. Use the interior level domains
$$
 \Omega_s=s^{-1}\{u>(1-s^2)/3\},\qquad
 u_s(z)=s^{-2}\{u(sz)-(1-s^2)/3\},\qquad 0<s<1.
$$
They are convex, with regular analytic boundary, by concavity of $\sqrt u$ on a convex domain (see the proof in [the proposal, §5](https://github.com/DelicateNorman/wake-kick-bound/blob/a7c8bcca2fb4b9cf0bb0ac77f6db3464d9d4033b/proof.md)). In detail the derivative of $\sqrt u$ along any outward ray is strictly negative near zero by the Hessian, and stays so by concavity. Thus the center is the unique maximum and intermediate levels are regular. The scaled problem is admissible with zero cubic term and quartic coefficient $s^2 c_4$. It cannot be a square. If $|c_4|>|q_4|$, choosing $s^2=|q_4|/|c_4|$ contradicts the exact order test for $\Omega_s$.

For $0<|z|<R$, the equation
$$
 J(\eta)=P(z),\qquad |\eta|<|z|^4
$$
has exactly one solution counted with multiplicity. A solution on the boundary circle would give $Q(e^{i\alpha}z)=P(z)$ for some angle, contrary to the complex-zero obstruction. On setting $\eta=z^4 v$, the function $(J(z^4v)-P(z))/z^4$ tends uniformly on $|v|\le1$ to $q_4v-c_4$. It therefore has one zero there for small nonzero $z$. The count stays constant by the argument principle on the connected punctured disk. The root is simple and unique, hence gives a holomorphic $\eta(z)$ there, removable at zero with $\eta(0)=0$. No global injectivity of $J$ is assumed.

Fix $0<\rho<R$. The map $\zeta\mapsto\eta(\rho\zeta)/\rho^4$ sends the disk to itself, fixes zero and is continuous on the closed disk. The harmonic extension of $|J(\rho^4 e^{it})|^2$ majorizes $|J(\rho^4\zeta)|^2$ in the disk. Composing this majorant with the map and taking means proves
$$
 \sum_{n\ge4}|c_n|^2 \rho^{2n}\le
 \sum_{j\ge1}|q_{4j}|^2 \rho^{8j}.
$$
This is an equality for a rotated square. Let $\rho\uparrow R$ by monotone convergence.

## 4. A second coefficient budget

For any of these cavities,
$$
 \int_\Omega |P''|^2\,dA \le 36|\Omega|.                      \tag{2}
$$
This is the two-dimensional Miranda–Talenti estimate in this normalization. For a direct proof exhaust the domain by regular convex inner levels of $U$. On each $D_t=\{U>t\}$, the divergence of $(\operatorname{cof}D^2U)\nabla U$ is $2\det D^2U$. The boundary flux is $\kappa(\partial_\nu U)^2$ because $D^2U[\tau,\tau]=\kappa\partial_\nu U$ for outward normal $\nu$, unit tangent $\tau$ and nonnegative curvature $\kappa$. Hence $\int_{D_t}(36-|P''|^2)\,dA\ge0$. Exhaustion proves (2), including at corners. Integration of the Taylor series on disks and passage to $R$ gives
$$
 \sum_{n\ge4}n^2(n-1)|c_n|^2 R^{2n-2}\le 36|\Omega|/\pi
 \le 72R^2<82.                                               \tag{3}
$$
For the square the right side before the area estimate is $144R^2/\pi$. Let $C=|q_4|^2R^8$. Its contribution to (3) is $48C/R^2$. Every other nonzero square index is at least eight, with multiplier at least $448/R^2$ relative to $|q_n|^2R^{2n}$. Section 3 and (1) imply
$$
 \sum_{n\ge4}|c_n|^2 R^{2n}
 \le (1-48/448)C+\frac{R^2}{448}\frac{144R^2}{\pi}<0.48.     \tag{4}
$$

Add (3) to 300 times (4). Per unit of $n^2|c_n|^2$ the multiplier
$$
 (n-1)R^{2n-2}+\frac{300R^{2n}}{n^2}
$$
exceeds $53/2$ for every $n\ge4$. Substitution of $1.063$ proves this for $4\le n\le11$ by rational arithmetic, and the first term alone suffices from twelve on. Thus the unweighted derivative sum is less than $2(82+300\cdot0.48)/53=452/53$. Finally $16K(r)^2/r^4=\sum_{n\ge4}n^2|c_n|^2r^{2n-6}/9$ by Parseval, as required.
