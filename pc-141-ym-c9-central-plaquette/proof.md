# One central SU(3) plaquette in free cubes and on tori

Partial result for [YM-C9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C9/) within [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/). The comparison below is in the weak-coupling parameter, uniformly over sizes. The question of thermodynamic uniqueness at fixed $b$ remains open.

## Setting and result

Use defining $SU(3)$ matrices on the positive edges of a four-dimensional unit lattice, inverse matrices on reversed edges and product probability Haar reference. The isotropic density is proportional to
$$
                 \exp\left(b\sum_p\operatorname{ReTr}U_p\right),\qquad b\ge1,
$$
once per unoriented elementary square. In the convention using normalized traces $\beta_W=3b$. Write $P_p=\operatorname{ReTr}U_p/3$.

Let $f_L$ denote the expectation at $p=(0,12)$ in the free vertex cube $[-L,L]^4$, $L\ge2$, retaining only complete faces. The same estimates hold in $[-L,L+1]^4$ and for symmetry images of the indicated pair of box and plaquette. Denote the periodic expectation on $(\mathbb Z/M\mathbb Z)^4$, $M\ge5$, by $p_M$. Constants are uniform in $L,M,b$. The result is for the indicated central square, without translation averaging in a free box.

**Theorem.** For an absolute $C$,
$$
 \frac{16}{27}-\frac Cb\le b(1-f_L)\le \frac{60}{61}+\frac{C}{\sqrt b},
 \qquad
 \left|b(1-p_M)-\frac23\right|\le C\left(M^{-1/3}+b^{-1/14}\right).
$$
In particular for every $L,M$,
$$
 -\frac{58}{183}-C'\left(M^{-1/3}+b^{-1/14}\right)
 \le b(f_L-p_M)\le
 \frac{2}{27}+C'\left(M^{-1/3}+b^{-1/14}\right). \tag{A}
$$
At each $b$ the corresponding bounds with $M^{-1/3}$ omitted apply simultaneously to **every** pair of subsequential free and periodic expectations. No differentiability condition on the pressure is imposed. In the joint limit $b,M\to\infty$ every limit point of the scaled difference lies in $[-58/183,2/27]$, uniformly in the free side.

There is also an explicit enclosure with no unspecified constants. With $L_b=\max(0,1-3/b)$, both expectations are between
$$
 \max\left(L_b,1-\frac{4}{3b}-\frac{320}{3b^2}\right)
 \quad\text{and}\quad
 1-\frac{16L_b^2}{27b}.
$$
A finite-$b$ improvement on the free side is in [section 4](4-finite.md).

## Proof map

1. [Cuts and variations](1-cuts.md) control all moments of each central face defect by free diagonal reflection or periodic transfer positivity. For the rescaled, traceless imaginary part of the holonomy with mean squared norm per color $v$, (2) gives $b(1-\mu)=4v/3+O(1/b)$. The four-link variation (4) and $\mu=1-O(1/b)$ give $v\ge4/9-O(1/b)$.
2. [The central cell](2-center.md) uses two crossing derivatives in one reflection space, two neighboring fields, a fourth-axis test and the cell curl identity. Their nonnegative combination gives the bound $v\le45/61+O(b^{-1/2})$ in free cubes.
3. [Periodic comparison](3-periodic.md) proves (10) for both parities of the torus side. Substitution into (2) proves the theorem, using $2/3-60/61=-58/183$ and $2/3-16/27=2/27$.
4. [Finite bounds](4-finite.md) gives global constants and two feasible leading moment lists showing a limitation of the free test. The [audit](audit.md) compares prior work and describes further checks.

The estimates put both central defects at order $1/b$ with a restricted discrepancy on that scale. They do not show that the difference vanishes as the sides grow at fixed coupling. They give no claim of a continuum theory or a mass gap.
